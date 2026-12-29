# 87_activity_limits/transfer_fit.R
# Identify external Frank sites more than the chosen distance from
# every test center, including test centers from the other atlas.
distant_sites <- function(x,target,margin) {
  keep <- x$panel=="frank"
  for (chrom in unique(x$chrom)) {
    i <- which(x$chrom==chrom)
    positions <- x$center[i]
    test <- sort(positions[target[i]])
    n <- findInterval(positions+margin,test)-findInterval(positions-margin,test,left.open=TRUE)
    keep[i[n>0L]] <- FALSE
  }
  stopifnot(!any(keep & target))
  keep
}

# A power changes each site's control measurement separately.
# The second family mixes that profile with a constant baseline.
transform_sites <- function(x,p,kind) {
  if (kind=="power") return(x^p)
  (1-p)+p*x
}
bin_residual <- function(data,p,kind) {
  x <- data$control/data$scale
  pred <- if (kind=="power") mean_in_order(x^p) else (1-p)+p*mean_in_order(x)
  means <- bin_means(matrix(pred,ncol=1L),data$bin)
  center_log(as.vector(means))-data$observed
}
# Minimize mean squared error over ten deciles and give each
# training date equal weight. Explicitly test both endpoints.
fit_transform <- function(cases,kind) {
  objective <- function(p) mean(vapply(cases,function(d) mean(bin_residual(d,p,kind)^2),0))
  solver <- reticulate::import("scipy.optimize")
  result <- solver$minimize_scalar(objective,bounds=c(1e-5,1),method="bounded",
                                  options=list(xatol=1e-9))
  if (!result$success) stop(result$message)
  p <- c(0,as.numeric(result$x),1)
  mse <- vapply(p,objective,0)
  list(parameter=p[which.min(mse)],trials=data.frame(p,mse))
}
