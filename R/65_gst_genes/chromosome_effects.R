# 65_gst_genes/chromosome_effects.R
# One paired difference or fitted slope is a genome-wide statistic.
# Delete whole autosomes, holding laboratory estimates and membership
# rules fixed. The interval measures genomic heterogeneity only.
delete_autosomes <- function(d,statistic) {
  a <- d[d$chrom %in% autosomes,]
  center <- statistic(a)
  estimates <- vapply(autosomes,function(chromosome)
      statistic(a[a$chrom!=chromosome,]),numeric(1))
  stopifnot(length(center)==1L,is.finite(center),all(is.finite(estimates)))
  n <- length(estimates)
  se <- sqrt((n-1)/n*sum((estimates-mean(estimates))^2))
  span <- qt(.975,n-1)*se
  list(center=center,low=center-span,high=center+span,omissions=estimates)
}
