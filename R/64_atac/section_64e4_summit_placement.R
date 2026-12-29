# 64_atac/section_64e4_summit_placement.R
# Do the summit windows fall in a union of peaks from two or more files?
# Unit    One reported summit window, then the number of assigned windows in each merged interval.
# Inputs  64b summit-coordinate report and 64e3 union-extent reconstruction.
# Outputs 64_atac/consensus/{summit_positions,per_extent}.tsv.gz and placements.tsv.
# From research/R in mariner_env run   Rscript 64_atac/section_64e4_summit_placement.R

source("shared/precision.R")
source("64_atac/peak_intervals.R")
out <- "64_atac/consensus"
summit <- readRDS("64_atac/tables/reports.rds")$summit
extent <- subset(read.delim(file.path(out,"extent.tsv.gz")),files>=2L)
data.table::setDTthreads(1L)

# 1. The original placement test put start + 200 into the BED
# start column, treating each window as a fixed 401 bp. Convert
# the start correctly for a second test. In a third, use the actual
# width, since several hundred merged regions exceed 401 bp.
positions <- with(summit,data.frame(rid,chr=seqnames,start,end,width,fold=Fold,FDR,
  fixed_bed=start+200L,first_center=start-1L+200L,
  midpoint=(start-1L+end)%/%2L))
print(with(positions,table(merged=width!=401,selected=FDR<.05,sign(fold))))
print(summary(positions$width))
ranges <- bed_ranges(extent)
distribution <- list()

# 2. A selected one-base position can be assigned to at most one
# of the disjoint union-extent intervals. Preserve the identities
# even if the number with any assignment remains unchanged.
for (rule in c("fixed_bed","first_center","midpoint")) {
  p <- positions[[rule]]
  q <- GenomicRanges::GRanges(positions$chr,IRanges::IRanges(p+1L,width=1L))
  hits <- GenomicRanges::findOverlaps(q,ranges,ignore.strand=TRUE)
  i <- S4Vectors::queryHits(hits)
  j <- S4Vectors::subjectHits(hits)
  stopifnot(!anyDuplicated(i))
  index <- rep(NA_integer_,length(p))
  index[i] <- j
  positions[[paste0(rule,"_region")]] <- index
  n <- tabulate(j,nbins=nrow(extent))
  extent[[paste0("n_",rule)]] <- n
  distribution[[rule]] <- data.frame(rule,assigned=sum(n),windows=nrow(summit),regions=length(n),
    absent=sum(n==0L),one=sum(n==1L),multiple=sum(n>1L))
}
summary <- do.call(rbind,distribution)
print(summary)
original <- positions$fixed_bed_region
updated <- positions$midpoint_region
positions$changed <- xor(is.na(original),is.na(updated)) |
                         (!is.na(original) & !is.na(updated) & original!=updated)
print(head(subset(positions,changed)))
write_precise(positions,file.path(out,"summit_positions.tsv.gz"))
write_precise(extent,file.path(out,"per_extent.tsv.gz"))
write_precise(summary,file.path(out,"placements.tsv"))
cat(sum(positions$changed),"midpoint assignments changed. Saved in",out,"\n")
