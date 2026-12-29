# 29_contacts/partner_subsets.R
# Two exploratory comparisons orient the contact ratio toward
# larger trimethylation, lower acetylation or higher ubiquitin.
source("29_contacts/partner_scores.R")
# The original descriptive tables averaged float32 vectors in
# single precision. This numerical primitive leaves the set and
# denominator of the average explicit in each caller.
mean_float32 <- function(x) {
  stopifnot(all(is.finite(x)),length(x)>0L)
  np <- reticulate::import("numpy",convert=FALSE)
  as.numeric(reticulate::py_to_r(np$mean(np$asarray(x,dtype="float32"))))
}
# For small subsets every central count in a group can be zero.
# Use the 3 × 3 average and compare it with each local control.
# The direct score comparison also includes partner bin coverage.
oriented_contrasts <- function(numerator,denominator,direct=FALSE) {
  chosen <- library_means(numerator)
  other <- library_means(denominator)
  value <- chosen["oe",,]/other["oe",,]
  names <- if (direct) c("oe","same","bait","partner","coverage","avg_log") else
                       c("oe",derived,"avg_log")
  result <- array(NA_real_,c(length(names),2L,6L),dimnames=list(names,age_levels,contact_samples))
  result["oe",,] <- log2(value)
  for (kind in c("same","bait","partner")) {
    field <- paste0("bg_",kind)
    if (direct) {
      result[kind,,] <- log2(value)-log2(chosen[field,,]/other[field,,])
    } else {
      result[paste0("relative_",kind),,] <- log2(value*(other[field,,]/chosen[field,,]))
    }
  }
  if (direct) result["coverage",,] <- log2(chosen["coverage",,]/other["coverage",,])
  difference <- log2(1+numerator[,"oe",,,drop=FALSE])-log2(1+denominator[,"oe",,,drop=FALSE])
  result["avg_log",,] <- library_means(difference)[1,,]
  stopifnot(all(is.finite(result)))
  result
}
# A genomic omission interval is reported only when the selected
# set contains three or more distinct chromosomes.
oriented_estimates <- function(contacts,numerator,denominator,chrom,direct=FALSE) {
  a <- contacts[numerator,,,,drop=FALSE]
  b <- contacts[denominator,,,,drop=FALSE]
  estimates <- oriented_contrasts(a,b,direct)
  chromosomes <- sort(unique(chrom),method="radix")
  deleted <- NULL
  if (length(chromosomes)>=3L) {
    deleted <- array(NA_real_,c(length(chromosomes),nrow(estimates),2L),
                     dimnames=list(chromosomes,dimnames(estimates)[[1]],age_levels))
    for (chr in chromosomes) {
      keep <- chrom!=chr
      partial <- oriented_contrasts(a[keep,,,,drop=FALSE],b[keep,,,,drop=FALSE],direct)
      deleted[chr,,] <- contact_differences(partial)
    }
  }
  list(scores=estimates,omitted=deleted)
}
