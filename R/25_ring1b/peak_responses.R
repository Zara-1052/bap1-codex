# 25_ring1b/peak_responses.R
# Bring the four sample comparisons into the same direction and keep
# the three alternative controls distinct from biological replication.
source("shared/quantile_bins.R")
source("25_ring1b/ring_windows.R")
source("shared/precision.R")

# Every contrast is numerator minus denominator on the log scale.
named_pairs <- data.table(
  pair=c("p1","p2","p3","p4","null ctrl2-ctrl1","null ctrl3-ctrl1","null ctrl3-ctrl2","null mut2-mut1",
         "mut3-mut1","mut3-mut2","cross mut1-ctrl2","cross mut1-ctrl3","cross mut2-ctrl1","cross mut2-ctrl3"),
  num=c("mut1","mut2","mut3","mut4","ctrl2","ctrl3","ctrl3","mut2","mut3","mut3","mut1","mut1","mut2","mut2"),
  den=c("ctrl1","ctrl2","ctrl3","ctrl4","ctrl1","ctrl1","ctrl2","mut1","mut1","mut2","ctrl2","ctrl3","ctrl1","ctrl3"))
first_six <- c("ctrl1","mut1","ctrl2","mut2","ctrl3","mut3")
# The bins are labelled zero to nine to align with the support table.
decile <- function(x) quantile_bins(x,10L,drop_duplicates=FALSE)-1L
call_by_fdr <- function(fdr,fold)
  ifelse(fdr<.05,ifelse(fold>0,"gain","loss"),"other")

# A pair-specific background shift can vary with binding intensity.
# For each peak, remove the median response of reference peaks in
# its own concentration decile. Require all relevant strata to exist.
remove_shift <- function(effect,bin,reference) {
  medians <- tapply(effect[reference],bin[reference],median)
  adjustment <- as.numeric(medians[as.character(bin)])
  if (anyNA(adjustment)) stop("No reference observations in a required concentration bin")
  effect-adjustment
}
log_cpm <- function(counts,size) {
  stopifnot(identical(names(size),colnames(counts)),all(size>0))
  log2(sweep(counts+.5,2L,size,"/")*1e6)
}
pair_changes <- function(signal,bin,reference,pairs=named_pairs) {
  ans <- vapply(seq_len(nrow(pairs)),function(i) {
    raw <- signal[,pairs$num[i]]-signal[,pairs$den[i]]
    remove_shift(raw,bin,reference)
  },numeric(nrow(signal)))
  colnames(ans) <- pairs$pair
  ans
}

# RING1B-centred and H2AK119ub-centred panels answer different
# questions. This first construction uses the RING1B summit to
# locate H2AK119ub. The independent review uses the converse in 25ah.
ub_at_ring <- function(source_row,anchors) {
  groups <- anchors[panel=="ring" & !is.na(ring_source_row),.(
       ub=if ("gain" %in% ub_direction) "gain" else if ("loss" %in% ub_direction) "loss" else "other"),
       by=ring_source_row]
  hit <- match(source_row,groups$ring_source_row)
  ifelse(is.na(hit),"not_enrolled",groups$ub[hit])
}

