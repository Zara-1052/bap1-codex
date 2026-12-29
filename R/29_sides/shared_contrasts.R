# 29_sides/shared_contrasts.R
# Apply the same unit of observation and support rules to chromatin,
# DNA modifications and nuclear RNA. A fixed arm at a different
# summit and a fixed side within a summit use different denominators.
source("29_sides/oriented_me3.R")
sensitivity_sets <- c("held","within_gene","normal","nonoverlap","no_new")
k36_comparisons <- function() {
  initial <- fread(file.path(side_root,"side_weights.tsv.gz"))[driver=="k36me2"]
  initial[,scope:="complete"]
  refit <- fread(file.path(side_root,"side_refit_weights.tsv.gz"))[scope %in% sensitivity_sets]
  rbind(initial,refit,use.names=TRUE)
}
fixed_sides <- function(extra=FALSE) {
  x <- k36_comparisons()[frac==.25]
  x[model=="unadjusted",scope:="raw"]
  x[model=="extended",scope:="extended"]
  fields <- c("scope","region","landmark","left","right")
  x <- x[,..fields]
  if (extra) {
    adjusted <- fread(file.path(side_root,"side_adjusted_weights.tsv.gz"))
    x <- rbind(x,adjusted[,..fields])
  }
  stopifnot(!anyDuplicated(x,by=c("scope","region","landmark")))
  split(x,by=c("scope","region"),sorted=TRUE)
}

# The original orientation is already balanced. Conditioning on
# coverage changes the genomic population. Renormalize total mass,
# allowing the resulting left and right shares to differ from 1/2.
paired_sides <- function(weight,d,eligible) {
  x <- side_mass(weight,d)
  chosen <- rowSums(x)>0
  use <- chosen & eligible
  total <- sum(x[use,])
  w <- if (total>0) x[use,,drop=FALSE]/total else NULL
  ess <- if (total>0) 1/sum(rowSums(w)^2) else 0
  stats <- data.table(n0=sum(chosen),n=sum(use),support=total,ess=ess)
  list(use=use,w=w,stats=stats)
}
oriented_pair <- function(w,left,right) {
  stopifnot(nrow(left)==nrow(w),identical(dim(left),dim(right)))
  a <- w[,1L]
  b <- w[,2L]
  list(upper=a*left+b*right,lower=b*left+a*right)
}
# Give the animal pairs equal weight, separately from the resampling
# of chromosomes. The smallest and largest cross-group differences
# need no pairing. A single pair has no library-based interval.
library_effect <- function(v,boot=NULL) {
  n <- length(v)%/%2L
  ctrl <- v[seq_len(n)]
  mut <- v[n+seq_len(n)]
  paired <- paired_or_welch(v)
  independent <- paired_or_welch(v,FALSE)
  result <- data.table(n_per_group=n,estimate=paired$estimate,low=paired$low,high=paired$high,
                 unpaired_low=independent$low,unpaired_high=independent$high,ctrl=mean(ctrl),mut=mean(mut),
                 min_cross=min(mut)-max(ctrl),max_cross=max(mut)-min(ctrl))
  if (!is.null(boot)) {
    diff <- rowMeans(boot[,n+seq_len(n),drop=FALSE]-boot[,seq_len(n),drop=FALSE])
    stopifnot(all(is.finite(diff)))
    q <- as.numeric(quantile(diff,c(.025,.975),type=7))
    result[,c("chr_low","chr_high"):=list(q[1L],q[2L])]
  }
  result
}
resample_sides <- function(chrom) {
  w <- chromosome_draws(chrom,seed=878839L)
  function(z) chromosome_totals(z,chrom,w)
}
# Between different loci, each arm has a separate unit mass. The
# draws can sample unequal amounts from the two groups, requiring
# separate denominator corrections for each chromosome sample.
between_contrast <- function(y,w,boot,measure="difference",pseudo=.25) {
  stopifnot(all(is.finite(y)),all(abs(colSums(w)-1)<1e-10))
  if (measure=="meanlog") y <- log2(y+pseudo)
  upper <- colSums(y*w[,1L])
  lower <- colSums(y*w[,2L])
  high <- boot(y*w[,1L])/as.vector(boot(w[,1L]))
  low <- boot(y*w[,2L])/as.vector(boot(w[,2L]))
  if (measure=="ratio") {
    point <- log2(upper/lower)
    sampled <- log2(high/low)
  } else {
    point <- upper-lower
    sampled <- high-low
  }
  list(upper=upper,lower=lower,point=point,sampled=sampled)
}
