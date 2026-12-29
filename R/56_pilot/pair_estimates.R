# 56_pilot/pair_estimates.R
# In each fit return the full estimates and 19 omissions. Use the same
# columns in all omissions and check the pooled fit by QR on actual sites.
source("56_pilot/shared_sides.R")
chromosome_products <- function(x,y,chrom) {
  stopifnot(nrow(x)==nrow(y),nrow(y)==length(chrom),all(chrom %in% 1:19),!is.unsorted(chrom),
            all(is.finite(x)),all(is.finite(y)))
  ends <- c(0,cumsum(tabulate(chrom,19L)))
  lapply(1:19,function(j) {
    take <- ends[j]+seq_len(ends[j+1]-ends[j])
    design <- x[take,,drop=FALSE]
    crossprod(design,cbind(design,y[take,,drop=FALSE]))
  })
}
solve_moments <- function(gram,predictors,outcomes) {
  xx <- gram[predictors,predictors,drop=FALSE]
  if (kappa(xx,exact=TRUE)>1e4) {
    print(xx)
    stop("Inspect the poorly conditioned score design")
  }
  solve(xx,gram[predictors,outcomes,drop=FALSE])
}
fit_paired_sites <- function(x,y,chrom) {
  pieces <- chromosome_products(x,y,chrom)
  full <- Reduce("+",pieces)
  slopes <- function(gram) solve_moments(gram,colnames(x),colnames(y))
  first <- slopes(full)
  direct <- lm.fit(x,y)$coefficients
  stopifnot(max(abs(first-direct))<1e-8)
  values <- vapply(c(list(full),lapply(pieces,function(part) full-part)),slopes,first)
  dimnames(values) <- list(colnames(x),colnames(y),c("full",autosomes))
  values
}

# The age suffix records which *other* batch defined a control gain.
# Transfer experiments first form a slope per mouse mask, then subtract
# the slopes computed from identical normal measurements.
paired_intervals <- function(fits) {
  stopifnot(setequal(names(fits),age_screens))
  values <- fits[age_screens]
  design <- expand.grid(feature=dimnames(values[[1]])[[1]],response=dimnames(values[[1]])[[2]],
                        stringsAsFactors=FALSE)
  estimates <- lapply(values,function(x) {
    z <- t(matrix(x,ncol=20L))
    colnames(z) <- paste(design$feature,design$response)
    z
  })
  first <- (estimates[["12"]][1,]+estimates[["22"]][1,])/2
  second <- (estimates[["11"]][1,]+estimates[["21"]][1,])/2
  bounds <- screen_interval(estimates)
  stopifnot(max(abs(bounds$value-(first+second)/2))<1e-9)
  data.frame(design,pair1=first,pair2=second,bounds[,-1],row.names=NULL)
}
