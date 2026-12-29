# 67_snp_blocks/b6n_private_sites.R
# A B6N observation is an allele at a single biallelic panel site.
# Supply chrom, zero-based pos0 and the REF/ALT counts for that site.
# Return site-level evidence, a library summary and 10 Mb sums.
summarize_b6n <- function(sites,identity,cap=10) {
  positive <- with(sites,ref+alt>0L)
  d <- sites[positive,,drop=FALSE]
  total <- d$ref+d$alt
  weight <- pmin(1,cap/total)
  d$bin <- d$pos0%/%10000000L
  d$a <- d$alt*weight
  d$n <- total*weight
  d$majority <- d$a/d$n>.5
  auto <- d$chrom!="chrX"
  local <- with(d,chrom=="chr14" & pos0>=21000000L & pos0<41000000L)
  numerator <- function(where) sum(d$a[where])/max(sum(d$n[where]),1e-9)
  summary <- data.frame(identity[c("lib","assay","genotype")],
    sites_with_reads=sum(auto),reads=sum(d$n[auto]),alt_frac=numerator(auto),
    sites_majority_alt=sum(d$majority[auto]),bap1_sites=sum(local),
    bap1_reads=sum(d$n[local]),bap1_alt_frac=numerator(local))
  # A zero denominator produced a zero historically. The companion
  # site count distinguishes it from a measured all-REF sample.
  bins <- if (nrow(d)) aggregate(cbind(a,n)~chrom+bin,d,sum) else
    data.frame(chrom=character(),bin=integer(),a=numeric(),n=numeric())
  bins$lib <- rep(identity$lib,nrow(bins))
  bins <- bins[order(bins$chrom,bins$bin,method="radix"),]
  list(sites=d,library=summary,bins=bins)
}
