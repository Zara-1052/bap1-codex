# 65_methylation_panels/polycomb_odds.R
# Each comparison has one case group and one mutually exclusive
# comparator. An exposure is a peak or gene label, independent of the
# direction code. Return a, b, c and d in row-major table order.
odds_cells <- function(case,comparator,exposed) {
  stopifnot(!anyNA(case),!anyNA(comparator),!anyNA(exposed),!any(case & comparator))
  cbind(a=case & exposed,b=case & !exposed,c=comparator & exposed,d=comparator & !exposed)
}
sample_or <- function(n) n[1]*n[4]/(n[2]*n[3])
two_sided <- function(n) fisher.test(matrix(n,nrow=2,byrow=TRUE),conf.int=FALSE)$p.value

# Within each stratum use the original count products and its own
# denominator. There are three historical small-cell conventions.
mh_estimate <- function(cells,group,half=c("zero","none","all")) {
  half <- match.arg(half)
  use <- rowSums(cells)>0L
  stopifnot(!anyNA(group[use]))
  counts <- rowsum(1.0*cells[use,,drop=FALSE],group[use])
  present <- rowSums(counts[,1:2,drop=FALSE])>0 & rowSums(counts[,3:4,drop=FALSE])>0
  keep <- if (half=="zero") present else rep(TRUE,nrow(counts))
  small <- rowSums(counts==0)>0
  correction <- switch(half,zero=.5*small,none=rep(0,nrow(counts)),all=rep(.5,nrow(counts)))
  adjusted <- counts+correction
  terms <- data.frame(stratum=as.integer(rownames(counts)),counts,keep,correction,
    numerator=adjusted[,1]*adjusted[,4]/rowSums(adjusted),
    denominator=adjusted[,2]*adjusted[,3]/rowSums(adjusted))
  estimate <- sum(terms$numerator[keep])/sum(terms$denominator[keep])
  list(ratio=estimate,terms=terms)
}

# The chromosome interval is conditional on observed peak calls.
# Sample with labels shared by all four cells and exclude a zero-cell
# resample before taking the percentile limits on the log odds scale.
chromosome_odds <- function(cells,chr,draws) {
  use <- chr %in% mouse_autosomes & rowSums(cells)>0L
  totals <- rowsum(1.0*cells[use,],factor(chr[use],levels=draws$labels))
  stopifnot(identical(rownames(totals),draws$labels))
  sets <- draws$times %*% totals
  ok <- rowSums(sets==0)==0
  lor <- log(sets[ok,1]*sets[ok,4]/(sets[ok,2]*sets[ok,3]))
  list(counts=totals,kept=ok,log_or=lor,limits=exp(percentiles(lor)))
}
