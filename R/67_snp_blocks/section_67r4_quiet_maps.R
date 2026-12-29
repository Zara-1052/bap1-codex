# 67_snp_blocks/section_67r4_quiet_maps.R
# Is the quiet H2AK119ub pattern visible without masking the Cre interval?
# Unit    One autosomal megabase per chromatin mark and collection date.
# Inputs  67r1 per-library counts, 20a public metadata, 22 class labels and retained masks.
# Outputs 67_snp_blocks/redteam/{band_support,quiet_masked,unexcluded,claim3_mb_table}.tsv.gz.
# From research/R run   Rscript 67_snp_blocks/section_67r4_quiet_maps.R

source("shared/precision.R")
source("67_snp_blocks/review_maps.R")
# The best_quality comparison changes only the low-MAPQ proxy.
# Keep its output apart from the original first-observation calculation.
base <- "67_snp_blocks/redteam"
policy <- Sys.getenv("REDTEAM_QUALITY","first")
stopifnot(policy %in% c("first","best_quality"))
out <- if (policy=="first") base else file.path(base,policy)
folder <- file.path(out,"counts")
out <- Sys.getenv("REDTEAM_MAP_FOLDER",out)
dir.create(out,recursive=TRUE,showWarnings=FALSE)
roster <- file.path(base,"counts")
labels <- "22_ubiquitin/tables/labels"
masks <- c(file.path(Sys.getenv("BAP1_REPOS","/data2/codex/repos"),"mariner_hi-c/tads/cre_artifact_blacklist.bed"),
           file.path(Sys.getenv("LAB_2","/data2/rs_256"),"workdir/Func_annotation_v2/250123blacklist.bed"))
sources <- read_review(file.path(roster,"inputs.tsv"))
meta <- read_review("20_fragments/tables/public_metadata.tsv")
meta <- meta[meta$run_accession %in% sources$srr,]
metadata <- data.frame(srr=meta$run_accession,public_name=meta$public_name,
   mark=sub("(Ctrl|Mut)[0-9]+$","",meta$public_name),genotype=ifelse(grepl("Mut",meta$public_name),"mut","ctrl"),
   date=meta$collection_date,sex=meta$sex)
data.table::setDTthreads(1L)
stopifnot(!anyDuplicated(metadata$srr),setequal(metadata$srr,sources$srr))

# 1. Determine support independently for the two masks. A 50 bp
# label contributes its whole width. The terminal bin may be partial
# in physical sequence. These are the exact historical denominators.
exclude <- do.call(rbind,lapply(masks,function(path) read.delim(path,header=FALSE)[1:3]))
support <- do.call(rbind,lapply(paste0("chr",1:19),function(chr) {
  lab <- readRDS(file.path(labels,paste0(chr,".rds")))$lab
  mb <- (seq_along(lab)-1L)%/%20000L+1L
  n <- length(lab)%/%20000L+1L
  quiet <- lab==0L | lab==1L
  retained <- quiet
  regions <- exclude[exclude[[1]]==chr,]
  for (i in seq_len(nrow(regions))) {
    a <- regions[i,2]%/%50L+1L
    b <- min(length(lab),(regions[i,3]-1L)%/%50L+1L)
    if (a<=b) retained[a:b] <- FALSE
  }
  data.frame(chrom=chr,mb=seq_len(n)-1L,quiet_bp=tabulate(mb[quiet],nbins=n)*50L,
    readable_bp=tabulate(mb[lab!=7L],nbins=n)*50L,quiet_excl_bp=tabulate(mb[retained],nbins=n)*50L)
}))
keep <- support$quiet_excl_bp>=200000
all_quiet <- support$quiet_bp>=200000
print(table(keep,all_quiet))
write_precise(support,file.path(out,"band_support.tsv.gz"))

# 2. Reassemble all library counts by chromosome and bin, preserving
# record order. Keep the readable denominator for every mark.
ids <- metadata$srr
windows <- lapply(ids,function(id) read_review(file.path(folder,paste0("mb_",id,".tsv.gz"))))
for (i in seq_along(ids)) {
  x <- windows[[i]]
  if (!identical(mb_key(x),mb_key(support)) || !all(x$srr==ids[i])) stop("Wrong grid in ",ids[i])
}
metrics <- setdiff(names(windows[[1]]),c("chrom","mb","srr"))
counts <- setNames(lapply(metrics,function(name) {
  values <- do.call(cbind,lapply(windows,"[[",name))
  colnames(values) <- ids
  values
}),metrics)
totals <- setNames(vapply(ids,function(id)
  read_review(file.path(roster,paste0("tot_",id,".tsv")))$readable_total,0),ids)
stopifnot(all(colSums(counts$readable)==totals))
write_precise(metadata,file.path(out,"map_libraries.tsv"))
saveRDS(list(counts=counts,totals=totals,metadata=metadata,support=support,
             keep=keep,all_quiet=all_quiet),file.path(out,"map_inputs.rds"))

# 3. Inspect a single date. Center on all quiet counts before the
# 200 kb support filter. Compare the same calculation for the other
# three calendar dates and for the alternative masks.
ub <- subset(metadata,mark=="H2AK119ubLate")
day <- ub$date[1]
cases <- ub$srr[ub$date==day & ub$genotype=="mut"]
controls <- ub$srr[ub$date==day & ub$genotype=="ctrl"]
m <- rowSums(counts$quiet_excl[,cases,drop=FALSE])
c <- rowSums(counts$quiet_excl[,controls,drop=FALSE])
mut <- sum(totals[cases])
ctrl <- sum(totals[controls])
shift <- log2((sum(m)/mut)/(sum(c)/ctrl))
example <- log2(((m+.5)/mut)/((c+.5)/ctrl))-shift
print(head(data.frame(support[keep,],mutant=m[keep],control=c[keep],lr=example[keep])))
uncensored <- centered_map("H2AK119ubLate",counts$quiet,metadata,totals)
keys <- c(ub="H2AK119ubLate",ac="H3K27acLate",me1="H3K27me1Late",k4="H3K4me3")
maps <- lapply(keys,function(mark) centered_map(mark,counts$quiet_excl,metadata,totals)[keep,,drop=FALSE])
stopifnot(identical(unname(maps$ub[,day]),unname(example[keep])))
saveRDS(maps,file.path(out,"date_maps.rds"))
write_precise(data.frame(support[keep,1:2],maps$ub,check.names=FALSE),file.path(out,"quiet_masked.tsv.gz"))
unmasked <- data.frame(support[all_quiet,1:2],uncensored[all_quiet,],check.names=FALSE)
write_precise(unmasked,file.path(out,"unexcluded.tsv.gz"))

# 4. Compare the genotype ratio of low-quality fractions with the
# ratio of all unique endpoints. Center each diagnostic by its date
# median within retained regions. These are proxies for mapping bias.
dates <- colnames(maps$ub)
lowq <- (rowSums(counts$lowq)/rowSums(counts$all_anyq))[keep]
mapping <- depth <- matrix(NA_real_,sum(keep),length(dates),dimnames=list(NULL,dates))
for (day in dates) {
  fraction <- function(label) {
    chosen <- ub$srr[ub$date==day & ub$genotype==label]
    all <- rowSums(counts$all_anyq[keep,chosen,drop=FALSE])
    low <- rowSums(counts$lowq[keep,chosen,drop=FALSE])
    list(ratio=(low+.5)/(all+.5),depth=all+.5)
  }
  m <- fraction("mut")
  c <- fraction("ctrl")
  ratio <- log2(m$ratio/c$ratio)
  shift <- log2(m$depth/c$depth)
  mapping[,day] <- ratio-median(ratio)
  depth[,day] <- shift-median(shift)
}
means <- data.frame(support[keep,1:2],as.data.frame(lapply(maps,rowMeans)),lowq_frac=lowq,cnv_proxy=rowMeans(mapping))
write_precise(means,file.path(out,"other_maps.tsv.gz"))
write_precise(data.frame(support[keep,1:2],mapping,check.names=FALSE),file.path(out,"background.tsv.gz"))
write_precise(data.frame(support[keep,1:2],depth,check.names=FALSE),file.path(out,"all_depth.tsv.gz"))
colnames(mapping) <- paste0("cnv_",dates)
colnames(depth) <- paste0("depth_",dates)
table <- data.frame(means,mapping,depth,check.names=FALSE)
write_precise(map_digits(table,4L),file.path(out,"claim3_mb_table.tsv.gz"))

# 5. Rank the mean of each measure across retained bins before
# selecting the 20 lowest and highest H2AK119ub measurements.
ranked <- as.data.frame(lapply(means[-(1:2)],function(x) rank(x,ties.method="average")/length(x)))
names(ranked) <- paste0(names(ranked),"_pct")
index <- order(means$ub)
extreme <- c(head(index,20L),tail(index,20L))
tails <- cbind(means[extreme,],ranked[extreme,])
print(colMeans(ranked[head(index,20L),]))
print(colMeans(ranked[tail(index,20L),]))
write_precise(map_digits(tails,3L),file.path(out,"claim3_extreme_bins_cross_mark.tsv"))
write_precise(tails,file.path(out,"extreme_unrounded.tsv"))
cat(nrow(means),"masked and",nrow(unmasked),"unexcluded quiet bins saved in",out,"\n")
