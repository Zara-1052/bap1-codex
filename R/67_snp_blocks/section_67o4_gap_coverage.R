# 67_snp_blocks/section_67o4_gap_coverage.R
# Why do the high-frequency markers provide little information at chr8:44–49 Mb?
# Unit    One Mb, before the lab mask, after masking and after requiring covered sites.
# Inputs  Retained verifier gap counts, 67p2 k6 depths or full 67o counts, plus 67h dosage.
# Outputs 67_snp_blocks/tables/{gap_coverage,cre_exclusions,linked_exposure}.tsv.
# From research/R run   Rscript 67_snp_blocks/section_67o4_gap_coverage.R

source("shared/precision.R")
out <- "67_snp_blocks/tables"
review <- "../reviews/opus_audit/snp_blocks/verify"
input <- Sys.getenv("SNP_PILEUP_SUMMARY","")
mask <- Sys.getenv("BAP1_CRE_BED","/data2/codex/repos/mariner_hi-c/tads/cre_artifact_blacklist.bed")
measured <- readRDS(file.path(out,"library_windows.rds"))
segments <- read.delim(file.path(out,"genotype_associated_intervals.tsv"))
data.table::setDTthreads(1L)

# 1. Count potential variants separately from covered observations.
# The table printed before removing either B6 substrain is the last
# retained evidence for the number of candidate markers in the gap.
if (nzchar(input)) {
  support <- read.delim(file.path(input,"gap_counts.tsv"))
  k6 <- read.delim(file.path(input,"k6/window_calls.tsv.gz"))
} else {
  lines <- readLines(file.path(review,"logs/build_sites_v.log"))
  header <- grep("union_notlabN",lines)
  stopifnot(length(header)==1L)
  support <- read.table(text=paste(lines[(header+2):(header+13)],collapse="\n"),
    col.names=c("mb",strsplit(trimws(lines[header]),"[[:space:]]+")[[1]]))
  k6 <- read.delim("67_snp_blocks/regional/k6/window_calls.tsv.gz")
}
stopifnot(identical(support$mb,40:51))
support$masked <- support$union-support$union_notlabN
support$shared_lost_to_mask <- support$n_classical_ge6-support$ge6_notlabN
support$k6_observed <- vapply(support$mb,function(i)
  sum(k6$chrom=="chr8" & k6$mb==i & k6$nn>0),integer(1))
support$k6_measured <- vapply(support$mb,function(i)
  sum(k6$chrom=="chr8" & k6$mb==i & k6$nn>=20),integer(1))
j <- match(paste0("chr8:",support$mb),rownames(measured$dose))
support$primary_measured <- rowSums(!is.na(measured$dose[j,,drop=FALSE]))
print(support)
write_precise(support,file.path(out,"gap_coverage.tsv"))

# 2. Compare the post hoc linked span with the actual exclusion
# intervals. All intervals are zero-based and half-open. Merge the
# exclusions first, so no base can be subtracted twice.
exclusions <- read.table(mask,sep="\t",header=FALSE,comment.char="#",quote="",
                         col.names=c("chrom","start","end","name"))
print(exclusions)
write_precise(exclusions,file.path(out,"cre_exclusions.tsv"))
ranges <- function(x) GenomicRanges::GRanges(x$chrom,IRanges::IRanges(x$start+1L,x$end))
black <- GenomicRanges::reduce(ranges(exclusions))
linked <- transform(segments,start=start_mb*1e6,end=end_mb*1e6)
linked$excluded_bp <- vapply(seq_len(nrow(linked)),function(i) {
  bases <- GenomicRanges::intersect(ranges(linked[i,]),black,ignore.strand=TRUE)
  as.numeric(sum(GenomicRanges::width(bases)))
},numeric(1))
linked$retained_bp <- with(linked,end-start-excluded_bp)
print(linked)
write_precise(linked,file.path(out,"linked_exposure.tsv"))
cat("Saved gap availability and overlap with lab exclusions to",out,"\n")
