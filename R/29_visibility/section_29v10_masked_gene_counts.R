# 29_visibility/section_29v10_masked_gene_counts.R
# How much H3K27me3 is recovered inside the same blocks, genes and marker regions?
# Unit    one library and reference per block, retained coding gene, marker or control summit
# Inputs  29v05–07 pairs and controls, 29c05/08/15 coding units and 29m04 recovered reference regions
# Outputs 29_visibility/tables/ within_mask_adult_counts.tsv.gz, within_mask_adult_checks.tsv and within_mask_regions.tsv.gz
# From research/R in mariner_env run
# Rscript 29_visibility/section_29v10_masked_gene_counts.R

library(data.table)
setDTthreads(1L)
source("29_visibility/fragment_visibility.R")
coding <- "29_coding/tables"
marker_path <- "29_marker/tables/marker_recovered.tsv.gz"
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
samples <- fread(file.path(out,"mapping_receipts.tsv"))[stage=="adult"][order(condition,rep)]
stopifnot(identical(samples$condition,rep(c("ctrl","mut"),each=4L)),all(samples$rep==rep(1:4,2)))

# 29v10.1  Link every retained segment to the original unit ----
# Do not fill the gaps between disjoint retained pieces. A
# marker instead spans one interval. Fixed summit windows are
# independent controls for recovering the 29v07 counts.
blocks <- fread(file.path(coding,"me1_blocks_positions.tsv.gz"))
genes <- fread(file.path(coding,"coding_methyl_forms.tsv.gz"))
markers <- fread(marker_path)
summits <- fread(file.path(window_path,"mask_windows.tsv.gz"))[panel=="summit"]
parts <- fread(file.path(coding,"me1_blocks_parts.tsv.gz"))
segments <- fread(file.path(coding,"coding_segments.tsv.gz"))[scope=="coding" & id %in% genes$id]
example <- parts$block[which(duplicated(parts$block))[1L]]
print(parts[block==example])
unit_regions <- function(name,units,pieces,field,width) {
  id <- units[[field]]
  index <- match(pieces[[field]],id)
  stopifnot(!anyDuplicated(id),!anyNA(index),setequal(index,seq_len(nrow(units))),
            all(units$chrom[index]==pieces$chrom))
  bp <- rowsum(pieces$end-pieces$start,index)[,1L]
  if (!all(bp==units[[width]])) stop(name," incorrect width for ",id[which(bp!=units[[width]])[1L]])
  # Use the unit's actual identifier, including the original
  # numerical block labels, when joining the four populations.
  roster <- data.table(panel=name,chrom=units$chrom,id=as.character(id),bp=bp)
  setnames(roster,"id","key")
  regions <- pieces[,.(chrom,start,end)]
  regions[,row:=index]
  list(roster=roster,regions=regions)
}
sets <- list(unit_regions("block",blocks,parts,"block","bp"),
             unit_regions("gene",genes,segments,"id","retained_bp"),
             unit_regions("reference",markers,markers,"id","gene_bp"),
             unit_regions("check",summits,summits,"key","bp"))
roster <- rbindlist(lapply(sets,"[[","roster"))
offset <- 0L
for (i in seq_along(sets)) {
  sets[[i]]$regions[,row:=row+offset]
  offset <- offset+nrow(sets[[i]]$roster)
}
pieces <- rbindlist(lapply(sets,"[[","regions"))
write_precise(pieces,file.path(out,"within_mask_regions.tsv.gz"))
print(roster[,.(n=.N,retained_bp=sum(as.numeric(bp))),by=panel])

# 29v10.2  Verify summit identities before joining the new measurements ----
check <- roster$panel=="check"
previous <- fread(file.path(window_path,"mask_units.tsv.gz"))[,row:=.I][panel=="summit"]
lookup <- previous[match(roster$key[check],key)]
stopifnot(nrow(lookup)==5037L,identical(lookup$chrom,roster$chrom[check]),!anyNA(lookup$row))
indices <- split(seq_len(nrow(pieces)),pieces$chrom)

# 29v10.3  Count half-open midpoint hits and check five intervals per chromosome ----
count_regions <- function(pairs,ref) {
  x <- mapped_interval(pairs,ref)
  kept <- x[outcome==5L]
  midpoint <- split(kept$mid,paste0("chr",kept$ch))
  n <- integer(nrow(pieces))
  checks <- 0L
  for (chr in names(indices)) {
    i <- indices[[chr]]
    z <- sort.int(midpoint[[chr]],method="radix")
    stopifnot(length(z)>0L)
    n[i] <- findInterval(pieces$end[i],z,left.open=TRUE)-findInterval(pieces$start[i],z,left.open=TRUE)
    for (j in i[as.integer(seq(0,length(i)-1,length.out=5L))+1L]) {
      direct <- sum(z>=pieces$start[j] & z<pieces$end[j])
      if (n[j]!=direct) stop("Recount ",chr," at ",pieces$start[j])
      checks <- checks+1L
    }
  }
  counts <- rowsum(n,pieces$row)[,1L]
  stopifnot(sum(n)==sum(counts),all(counts>=0L))
  for (type in c("block","gene","reference")) {
    total <- sum(counts[roster$panel==type])
    stopifnot(total>0L,total<=nrow(kept))
  }
  list(counts=counts,checks=checks,depth=nrow(kept))
}
one_library <- function(i) {
  sample <- samples[i]
  id <- sample$run
  pairs <- read_paired_spots(id)
  control <- readRDS(file.path(out,"adult_counts",paste0(id,".rds")))
  measured <- list()
  for (ref in mask_labels) {
    z <- count_regions(pairs,ref)
    stopifnot(z$depth==sample[[paste0(ref,"_high")]],all(control[lookup$row,ref]==z$counts[check]))
    info <- sample[,.(stage,condition,rep,hash=sha,method=ref,depth=z$depth,validation=sum(check),checks=z$checks)]
    info[,key:=id]
    measured[[ref]] <- list(values=z$counts[!check],info=info)
  }
  cat(id,"both references agree at all control summits\n")
  measured
}
all <- parallel::mclapply(seq_len(nrow(samples)),one_library,mc.cores=workers,mc.preschedule=FALSE)
if (any(vapply(all,inherits,TRUE,"try-error"))) stop("Review failed library measurement")
result <- roster[!check]
checks <- list()
for (i in seq_along(all)) for (ref in mask_labels) {
  column <- paste0(samples$run[i],"_",ref)
  result[,(column):=all[[i]][[ref]]$values]
  checks[[column]] <- all[[i]][[ref]]$info
}
write_precise(result,file.path(out,"within_mask_adult_counts.tsv.gz"))
write_precise(rbindlist(checks),file.path(out,"within_mask_adult_checks.tsv"))
cat("Saved",nrow(result),"units across",length(checks),"library-reference combinations in",out,"\n")
