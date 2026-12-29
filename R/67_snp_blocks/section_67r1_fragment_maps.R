# 67_snp_blocks/section_67r1_fragment_maps.R
# What fragments support the earlier megabase maps and H3K27ac-element comparisons?
# Unit    One adult public library × 1 Mb bin or one control H3K27ac element.
# Inputs  20a public metadata, 22 temporal elements and 50 bp labels, adult Parquets and two masks.
# Outputs 67_snp_blocks/redteam/counts/{mb,elem,hist,tot}_SRR* plus counting diagnostics.
# From research/R in mariner_env run   Rscript 67_snp_blocks/section_67r1_fragment_maps.R

suppressPackageStartupMessages(library(data.table))
source("shared/formats.R")
source("shared/precision.R")
source("67_snp_blocks/fragment_queries.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
labels <- "22_ubiquitin/tables/labels"
elements <- fread("22_ubiquitin/tables/temporal/element_effects.tsv.gz",select="id",nThread=1L)
public <- read.delim("20_fragments/tables/public_metadata.tsv")
masks <- c(file.path(Sys.getenv("BAP1_REPOS","/data2/codex/repos"),"mariner_hi-c/tads/cre_artifact_blacklist.bed"),
           file.path(Sys.getenv("LAB_2","/data2/rs_256"),"workdir/Func_annotation_v2/250123blacklist.bed"))
out <- Sys.getenv("REDTEAM_COUNTS","67_snp_blocks/redteam/counts")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
setDTthreads(1L)
chromosomes <- paste0("chr",1:19)
classes <- c("sub","mono","di")

# 1. Use the adult whole-depth fragment release. The 8 adult H3K27me3
# realignments were added in a later directory and do not enter here.
paths <- sort(Sys.glob(file.path(work,"retained/fragments/*.parquet")),method="radix")
runs <- sub("[.]parquet$","",basename(paths))
names <- public$public_name[match(runs,public$run_accession)]
inputs <- data.frame(srr=runs,library=names,path=paths)
stopifnot(!anyNA(names),!anyDuplicated(names))
inputs <- inputs[order(!startsWith(names,"H2AK119ubLate"),runs,method="radix"),]
print(table(sub("(Late|Ctrl|Mut).*","",names)))
write_precise(inputs,file.path(out,"inputs.tsv"))

# 2. Match the original quiet labels and exclusion tests. Every 50 bp
# bin touched by a half-open exclusion interval leaves the masked set.
regions <- rbindlist(lapply(masks,function(path)
  fread(path,header=FALSE,select=1:3,col.names=c("chrom","start","end"),nThread=1L)))
profile <- setNames(lapply(chromosomes,function(chr) {
  lab <- readRDS(file.path(labels,paste0(chr,".rds")))$lab
  quiet <- lab==0L | lab==1L
  excluded <- regions[chrom==chr]
  for (i in seq_len(nrow(excluded))) {
    left <- excluded$start[i]%/%50L+1L
    right <- min(length(quiet),(excluded$end[i]-1L)%/%50L+1L)
    if (left<=right) quiet[left:right] <- FALSE
  }
  list(label=lab,after=quiet)
}),chromosomes)
stopifnot(!anyDuplicated(elements$id),all(grepl("^chr[0-9]+:[0-9]+-[0-9]+$",elements$id)))
parts <- tstrsplit(elements$id,"[:-]")
elements$chrom <- parts[[1]]
elements$start <- as.integer(parts[[2]])
elements$end <- as.integer(parts[[3]])
print(head(elements))

# 3. The all-quality measurement keeps the first occurrence of an
# endpoint pair. The high-quality version filters first, so a template
# can appear in both the low-quality count and the high-quality panel.
# Quantify that intersection separately using unique physical keys.
count_chromosome <- function(path,number) {
  chr <- chromosomes[number]
  lab <- profile[[chr]]$label
  nmb <- as.integer(floor(length(lab)*50/1e6))+1L
  x <- fragment_chromosome(path,number)
  anyq <- unique(x,by=c("left","span"))
  high <- unique(x[mapq>=30L],by=c("left","span"))
  position <- anyq$left+anyq$span%/%2L
  low <- anyq$mapq<30L
  mb <- data.frame(chrom=chr,mb=seq_len(nmb)-1L,all_anyq=tabulate(position%/%1000000L+1L,nbins=nmb),
                  lowq=tabulate(position[low]%/%1000000L+1L,nbins=nmb))
  mid <- high$left+high$span%/%2L
  band <- pmin(mid%/%50L+1L,length(lab))
  mark <- lab[band]
  valid <- mark!=7L
  quiet <- mark==0L | mark==1L
  mb_count <- function(use) tabulate(mid[use]%/%1000000L+1L,nbins=nmb)
  mb$readable <- mb_count(valid)
  mb$quiet <- mb_count(quiet)
  mb$quiet_excl <- mb_count(profile[[chr]]$after[band])
  mb$active <- mb_count(mark==4L)

  # 4. This study assigns a length of 250 bp to the middle class.
  # The 2 kb ring uses both flanks and excludes the element itself.
  size <- findInterval(high$span,c(120L,251L))+1L
  hist <- tabulate(pmin(high$span%/%10L,50L)+1L,nbins=51L)
  loci <- elements[chrom==chr]
  counts <- data.frame(id=loci$id)
  readable <- tabulate(size[valid],nbins=3L)
  for (k in seq_along(classes)) {
    name <- classes[k]
    mb[[paste0("quiet_",name)]] <- mb_count(quiet & size==k)
    values <- sort(mid[size==k],method="radix")
    body <- midpoint_counts(values,loci$start,loci$end)
    wider <- midpoint_counts(values,loci$start-2000L,loci$end+2000L)
    counts[[paste0("body_",name)]] <- body
    counts[[paste0("ring_",name)]] <- wider-body
  }
  stopifnot(all(rowSums(mb[paste0("quiet_",classes)])==mb$quiet),sum(hist)==nrow(high))
  diagnostic <- data.frame(chrom=chr,records=nrow(x),distinct=nrow(anyq),first_low=sum(low),
              high=nrow(high),both=sum(low)+nrow(high)-nrow(anyq),at_250=sum(high$span==250L))
  list(mb=mb,elem=counts,hist=hist,readable=readable,audit=diagnostic)
}
one_sample <- function(row) {
  parts <- lapply(1:19,function(number) count_chromosome(row$path,number))
  mb <- rbindlist(lapply(parts,"[[","mb"))
  elem <- rbindlist(lapply(parts,"[[","elem"))
  hist <- data.frame(len_bin10=0:50*10L,n=Reduce("+",lapply(parts,"[[","hist")))
  length_totals <- Reduce("+",lapply(parts,"[[","readable"))
  totals <- data.frame(readable_total=sum(mb$readable),quiet_total=sum(mb$quiet),
     readable_sub=length_totals[1],readable_mono=length_totals[2],readable_di=length_totals[3])
  stopifnot(nrow(elem)==nrow(elements),sum(length_totals)==totals$readable_total)
  for (key in c("mb","elem","hist","tot")) {
    x <- switch(key,mb=mb,elem=elem,hist=hist,tot=totals)
    x$srr <- row$srr
    path <- paste0(key,"_",row$srr,".tsv",if (key %in% c("mb","elem")) ".gz" else "")
    fwrite(x,file.path(out,path),sep="\t",quote=FALSE,nThread=1L)
  }
  cat(row$srr,row$library,totals$readable_total,"readable templates in",out,"\n")
  data.frame(srr=row$srr,rbindlist(lapply(parts,"[[","audit")))
}
diagnostic <- parallel::mclapply(seq_len(nrow(inputs)),function(i) one_sample(inputs[i,]),
                                 mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(diagnostic,is.data.frame,TRUE))
if (length(bad)) stop(inputs$srr[bad[1]]," ",diagnostic[[bad[1]]])
write_precise(rbindlist(diagnostic),file.path(out,"quality_keys.tsv"))
cat(nrow(inputs),"libraries saved in",out,"\n")
