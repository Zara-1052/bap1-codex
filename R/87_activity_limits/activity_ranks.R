# 87_activity_limits/activity_ranks.R
# Add libraries in sample order. A tie retains a common average
# rank, so adjacent deciles can have unequal numbers of sites.
mean_in_order <- function(y) {
  total <- y[,1]
  if (ncol(y)>1L) for (i in 2:ncol(y)) total <- total+y[,i]
  total/ncol(y)
}
bin_means <- function(y,bins) {
  n <- tabulate(bins)
  stopifnot(all(n>0),nrow(y)==length(bins))
  rowsum(y,bins,reorder=TRUE)/n
}
center_log <- function(y) log2(y)-mean(log2(y))
rms <- function(y) sqrt(mean(y^2))

# Compare two descriptions of the response of ten group means.
# The exponent of the power curve is restricted to [0,1]. The
# original bounded Brent solver supplies the scalar minimum only.
fit_profile <- function(control,mutant) {
  stopifnot(min(control,mutant)>0)
  x <- center_log(control)
  y <- center_log(mutant)
  slope <- sum(x*y)/sum(x^2)
  power <- max(0,min(1,slope))
  typical <- 2^mean(log2(control))
  normalized <- control/typical
  additive <- function(p) center_log(1-p+p*normalized)
  objective <- function(p) sum((y-additive(p))^2)
  solver <- reticulate::import("scipy.optimize")
  result <- solver$minimize_scalar(objective,bounds=c(0,1),method="bounded")
  if (!result$success) stop(result$message)
  p <- as.numeric(result$x)
  stats <- data.frame(slope,retained=power,linear_share_at_typical=p,
            rmse_proportional=rms(y-x),rmse_power=rms(y-power*x),rmse_linear_background=rms(y-additive(p)))
  list(summary=stats,power=power*x-x,background=additive(p)-x)
}
