# 63_chromatin_identity/null_counts.R
# One row per sampled locus, one column per library. The physical
# position is drawn once, then compared across all relevant libraries.
null_matrix <- function(d,field) {
  stopifnot(!anyDuplicated(d[c("locus","library")]))
  ids <- unique(d$library)
  loci <- sort(unique(d$locus))
  stopifnot(nrow(d)==length(ids)*length(loci))
  counts <- matrix(NA_real_,nrow=length(loci),ncol=length(ids),dimnames=list(loci,ids))
  counts[cbind(match(d$locus,loci),match(d$library,ids))] <- d[[field]]
  stopifnot(!anyNA(counts))
  counts
}
# Upper tail for the single-cell count under fixed 2 x 2 margins.
greater_probability <- function(a,b,c,d) {
  phyper(a-1,a+c,b+d,a+b,lower.tail=FALSE)
}
smoothed_ratio <- function(a,b,c,d) {
  ((a+.5)/(b+.5))/((c+.5)/(d+.5))
}
