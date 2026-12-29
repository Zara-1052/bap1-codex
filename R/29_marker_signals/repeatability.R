# 29_marker_signals/repeatability.R
# Compare correlations on identical chromosomes even if a panel has
# no measured genes on a chromosome. The source uses numeric chromosome
# order here, distinct from the lexical order of the summit resamples.
source("29_coding/block_measurements.R")
size_root <- "29_marker_signals/tables/size"
size_seed <- 672489L
size_columns <- c("me1_delta_A","me1_delta_B","adult_delta_A","adult_delta_B")
half_changes <- function(n,depth) {
  z <- historical_log(sweep((n+.5)*1e6,2L,depth,"/"))
  change <- z[,5:8]-z[,1:4]
  cbind(A=rowMeans(change[,1:2]),B=rowMeans(change[,3:4]))
}
# Covariance is based on weighted population moments. Add an
# intercept so the first row carries each term's weighted sum,
# and the first diagonal carries total mass on that chromosome.
block_moments <- function(y,w,chrom,draws) {
  stopifnot(all(is.finite(y)),min(w)>=0,abs(sum(w)-1)<1e-8,
            all(chrom %in% colnames(draws)))
  z <- cbind(1,y)
  p <- ncol(z)
  totals <- t(vapply(colnames(draws),function(chr) {
    i <- which(chrom==chr)
    observed <- z[i,,drop=FALSE]
    as.vector(crossprod(observed,w[i]*observed))
  },numeric(p*p)))
  mixed <- rbind(1,draws)%*%totals
  stopifnot(min(mixed[,1L])>0)
  m <- array(mixed/mixed[,1L],c(nrow(mixed),p,p))
  covariance <- m[,-1L,-1L,drop=FALSE]
  for (i in 2:p) for (j in 2:p)
    covariance[,i-1L,j-1L] <- m[,i,j]-m[,i,1L]*m[,1L,j]
  covariance
}
correlation <- function(m,i,j) {
  product <- m[,i,i]*m[,j,j]
  stopifnot(all(product>0))
  m[,i,j]/sqrt(product)
}
coupling <- function(v,w,chrom,draws) {
  x <- rowMeans(v[,1:2])
  y <- rowMeans(v[,3:4])
  # Hold ranks fixed across draws, including average ranks for ties.
  terms <- cbind(v,x,y,rank(x),rank(y))
  m <- block_moments(terms,w,chrom,draws)
  same <- (m[,1L,3L]+m[,2L,4L])/2
  separate <- (m[,1L,4L]+m[,2L,3L])/2
  product <- m[,1L,2L]*m[,3L,4L]
  valid <- m[,1L,2L]>0 & m[,3L,4L]>0
  # These scaled covariances estimate a common latent correlation
  # only under independent, mean-zero errors between collection halves.
  adjust <- function(value) {
    result <- rep(NA_real_,length(value))
    result[valid] <- value[valid]/sqrt(product[valid])
    result
  }
  list(pearson=correlation(m,5,6),rank=correlation(m,7,8),repeat_me1=correlation(m,1,2),
       repeat_me3=correlation(m,3,4),r_aa=correlation(m,1,3),r_bb=correlation(m,2,4),
       r_ab=correlation(m,1,4),r_ba=correlation(m,2,3),cross_cov=separate,same_cov=same,
       latent_cross=adjust(separate),latent_all=adjust((same+separate)/2),slope=m[,5,6]/m[,5,5],
       cov_me1=m[,1,2],cov_me3=m[,3,4],std_me1=sqrt(m[,5,5]),std_me3=sqrt(m[,6,6]))
}
# A reliability denominator can be undefined. No interval is
# reported if fewer than 95 percent of the draws are finite.
size_interval <- function(x,metric) {
  sample <- x[-1L]
  keep <- is.finite(sample)
  limits <- if (mean(keep)>=.95) as.numeric(quantile(sample[keep],c(.025,.975))) else c(NA_real_,NA_real_)
  data.table(metric=metric,estimate=x[1L],low=limits[1L],high=limits[2L],draws=length(sample),valid=sum(keep),
       outside=if (startsWith(metric,"latent")) sum(keep & abs(sample)>1) else 0L)
}

