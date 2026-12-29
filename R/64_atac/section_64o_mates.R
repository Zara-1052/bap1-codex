# 64_atac/section_64o_mates.R
# Do large apparent gains contain abnormal mate pairs indicative of transgene DNA?
# Unit    One primary mapped read at a selected peak, region or reference.
# Inputs  64a sorted BAMs and 64b full-peak controls, folds and FDRs.
# Outputs 64_atac/mates/{regions,read_signatures,mate_check_by_library,mate_check_summary}.tsv,
#         and analogous BED results with the one-base full-peak correction.
# From research/R in mariner_env run   Rscript 64_atac/section_64o_mates.R

suppressPackageStartupMessages({library(Rsamtools);library(GenomicRanges)})
source("shared/precision.R")
source("shared/formats.R")
folder <- "64_atac/tables"
out <- "64_atac/mates"
dir.create(out,showWarnings=FALSE)
data.table::setDTthreads(1L)
samples <- read.delim(file.path(folder,"libraries.tsv"))
full <- readRDS(file.path(folder,"reports.rds"))$full
np <- reticulate::import("numpy",convert=FALSE)

# 1. Select the first 100 in descending Fold and ascending control
# signal among gains. A separate random reference draws without
# replacement from the non-significant rows. pandas.sample used
# the legacy RandomState stream, not default_rng.
gain <- which(full$Fold>0 & full$FDR<.05)
reference <- which(full$FDR>=.05)
rng <- np$random$RandomState(7L)
draw <- as.integer(array_from_file(rng$choice(length(reference),size=100L,replace=FALSE)))
sets <- list(top100_fold_up=head(gain[order(-full$Fold[gain])],100),
             lowest100_ctrlconc_up=head(gain[order(full$Conc_ctrl[gain])],100),
             random100_notsig=reference[draw+1L])
selected <- lapply(names(sets),function(name) {
  x <- full[sets[[name]],]
  data.frame(set=name,rank=seq_len(nrow(x)),rid=x$rid,chr=x$Peak_Chr,start=x$Peak_Start-1L,end=x$Peak_End)
})
specific <- data.frame(set=c("cre_Atoh1","cre_insertion","cre_haplotype_block","chr14_2_8Mb"),
  rank=1L,rid=NA_integer_,chr=c("chr6","chr8","chr8","chr14"),
  start=c(64725000L,49660000L,30000000L,2000000L),end=c(64735000L,49835000L,43000000L,8000000L))
regions <- rbind(do.call(rbind,selected),specific)
regions$bed_start <- regions$start+as.integer(!is.na(regions$rid))
print(head(regions))
write_precise(regions,file.path(out,"regions.tsv"))

# 2. Scan each half-open interval independently. Preserve every
# eligible alignment in overlapping query sets. A mate mapped to
# another chromosome counts only if its unmapped flag is absent.
ranges <- with(regions,GRanges(chr,IRanges(start+1L,end)))
# ScanBamParam groups the ranges by chromosome. Scan each distinct
# coordinate once and restore the original order, including regions
# that belong to both gain sets, by matching a full coordinate key.
query_keys <- as.character(ranges)
print(table(membership=table(query_keys)))
parameters <- ScanBamParam(which=unique(ranges),what=c("flag","rname","mrnm","mapq","pos","cigar"))
read_signature <- function(x,region) {
  keep <- bitwAnd(x$flag,4L+256L+2048L)==0L & x$mapq>=15L
  unmapped <- bitwAnd(x$flag,8L)!=0L
  elsewhere <- !unmapped & x$mrnm!=x$rname
  # Accept any soft-clip run of at least 20 bases, including 100+.
  clip <- grepl("(^|[^0-9])([2-9][0-9]|[1-9][0-9]{2,})S",x$cigar)
  stopifnot(!anyNA(elsewhere[keep]))
  right <- x$pos-1L+GenomicAlignments::cigarWidthAlongReferenceSpace(x$cigar)
  bed <- keep & right>region$bed_start
  count <- function(ok) c(reads=sum(ok),mate_unmapped=sum(unmapped[ok]),
                           mate_other_chr=sum(elsewhere[ok]),clip20=sum(clip[ok]))
  rbind(reported=count(keep),bed=count(bed))
}
detail <- lapply(seq_len(nrow(samples)),function(i) {
  x <- Rsamtools::scanBam(samples$bam[i],param=parameters)
  stopifnot(!anyDuplicated(names(x)),setequal(names(x),query_keys))
  index <- match(query_keys,names(x))
  stopifnot(identical(names(x)[index],query_keys))
  entries <- lapply(seq_along(index),function(j) read_signature(x[[index[j]]],regions[j,]))
  signatures <- do.call(rbind,entries)
  cat(samples$library[i],sum(signatures[rownames(signatures)=="reported","reads"]),"read-region records\n")
  data.frame(library=samples$library[i],genotype=samples$genotype[i],
             query=rep(seq_len(nrow(regions)),each=2L),set=rep(regions$set,each=2L),
             definition=rownames(signatures),signatures,row.names=NULL)
})
records <- do.call(rbind,detail)
write_precise(records,file.path(out,"read_signatures.tsv"))

# 3. Group estimates divide pooled event counts by pooled reads.
# They are read-weighted, so keep the twelve animal summaries as well.
counts <- c("reads","mate_unmapped","mate_other_chr","clip20")
add_percent <- function(x) {
  for (event in counts[-1L]) x[[paste0("pct_",event)]] <- 100*x[[event]]/pmax(x$reads,1L)
  x
}
for (scope in c("reported","bed")) {
  d <- subset(records,definition==scope)
  individual <- aggregate(d[counts],d[c("library","genotype","set")],sum)
  individual <- individual[order(match(individual$library,samples$library),match(individual$set,regions$set)),]
  pooled <- aggregate(individual[counts],individual[c("set","genotype")],sum)
  pooled <- pooled[order(pooled$set,pooled$genotype,method="radix"),]
  print(add_percent(pooled))
  prefix <- if (scope=="reported") "mate_check" else "bed_mate_check"
  write_precise(add_percent(individual),file.path(out,paste0(prefix,"_by_library.tsv")))
  write_precise(add_percent(pooled),file.path(out,paste0(prefix,"_summary.tsv")))
}
cat("Saved both mate signatures for",nrow(regions),"queries in",out,"\n")
