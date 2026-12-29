# 85_window_prediction/score_windows.R
# Restore the site order within a screen before sorting forecasts.
# A tie that straddles a cutoff can otherwise move a site to a tail.
source("85_window_prediction/held_windows.R")
prediction_names <- function(models=window_models()) {
  unlist(lapply(names(models),function(m) c(m,if (m %in% unmarked_models) paste0(m,"_other"))))
}
held_cohort <- function(screen,sex,outcome,folder=window_fits) {
  raw <- lapply(0:4,function(k) readRDS(prediction_file(screen,sex,outcome,k,folder)))
  x <- dplyr::bind_rows(raw)
  stopifnot(!anyDuplicated(x$site),all(x$test_sex==sex),all(x$screen==screen),all(x$outcome==outcome))
  x[order(x$site), ]
}
# Carry the stored single precision through the two sums used for the
# denominator and the cross-sex covariance. Predictors are doubles.
# Keep every formula here. NumPy supplies the original float32 reductions.
mean32 <- function(x,np) reticulate::py_to_r(np$mean(np$array(x,dtype="float32"))$item())
center32 <- function(x,np) float32(x-mean32(x,np))
# For a subset and one learner, summarize squared error on the full
# set and again without each autosome. Deletions use the original
# subset mean for the denominator. They do not refit the trees.
prediction_score <- function(d,model,np) {
  y <- d$response
  y_centered <- center32(y,np)
  other <- center32(d$other_sex,np)
  contribution <- float32(y_centered^2)
  denominator <- reticulate::py_to_r(np$sum(np$array(contribution,dtype="float32"))$item())
  cross <- reticulate::py_to_r(np$dot(np$array(y_centered,dtype="float32"),np$array(other,dtype="float32"))$item())
  forecast <- d[[model]]
  residual <- y-forecast
  score <- 1-sum(residual^2)/denominator
  rank_agreement <- cor(y,forecast,method="spearman")
  chr <- as.integer(sub("^chr","",d$chrom))
  by_chr <- rowsum(cbind(sse=residual^2,sst=contribution),chr)
  totals <- matrix(0,19L,2L)
  totals[as.integer(rownames(by_chr)), ] <- by_chr
  omitted <- -sweep(totals,2L,colSums(totals))
  deletion <- setNames(1-omitted[,1]/omitted[,2],autosomes)

  # The original quicksort order breaks prediction ties. Preserve the
  # underlying algorithm and order, and flag any ties at both boundaries.
  ix <- array_from_file(np$argsort(np$array(forecast),kind="quicksort"))+1L
  n <- max(1L,nrow(d)%/%5L)
  top <- tail(ix,n)
  bottom <- head(ix,n)
  tie <- c(low=forecast[ix[n]]==forecast[ix[n+1L]],high=forecast[ix[length(ix)-n]]==forecast[top[1]])
  estimate <- data.frame(model,n=nrow(d),cross_signal=float32(cross/denominator),q2=score,
                  rho=rank_agreement,high=mean32(y[top],np),low=mean32(y[bottom],np),per_tail=n,
                  low_below5=sum(y[bottom]< -5),high_above5=sum(y[top]>5),as.list(deletion))
  list(estimate=estimate,low=d$site[bottom],high=d$site[top],ties=tie)
}
# Compensated sum at the source precision, in screen then sex order.
# The grouped means of observed tail values and signal used float32.
group_mean32 <- function(x) {
  total <- error <- 0
  for (value in x) {
    centered <- float32(value-error)
    next_total <- float32(total+centered)
    error <- float32(float32(next_total-total)-centered)
    total <- next_total
  }
  float32(total/length(x))
}
