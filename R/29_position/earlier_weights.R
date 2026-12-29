# 29_position/earlier_weights.R
# Historical diagnostic. Recover the numerical path used to
# compute the position and sequence weights before gene signs
# were counted. The independent analysis is in 03–06.
source("29_position/pair_effects.R")

# Use the earlier reductions, pivoting and likelihood routine
# on the R-selected rows. Array order matters for the final
# bits of probabilities in a cancelling difference.
earlier_fit <- function(design,pair) {
  np <- reticulate::import("numpy",convert=FALSE)
  pivot <- reticulate::import("scipy.linalg",convert=FALSE)$qr
  logistic <- reticulate::import("statsmodels.api",convert=FALSE)
  sigmoid <- reticulate::import("scipy.special",convert=FALSE)$expit
  h <- pair$h
  l <- pair$l
  high_first <- h<l
  x <- (design[h,,drop=FALSE]-design[l,,drop=FALSE])*ifelse(high_first,1,-1)
  n <- nrow(x)
  column_sums <- function(y) array_from_file(np$sum(np$ascontiguousarray(y),axis=0L))
  centered <- sweep(x,2L,column_sums(x)/n,"-")
  variance <- (column_sums(centered^2)-column_sums(centered)^2/n)/n
  sd <- sqrt(variance)
  sd[sd==0] <- 1
  standardized <- sweep(centered,2L,sd,"/")
  decomposition <- pivot(np$ascontiguousarray(standardized),pivoting=TRUE,mode="economic")
  rank <- sum(abs(diag(array_from_file(decomposition[[1L]])))>1e-8)
  columns <- array_from_file(decomposition[[2L]])[seq_len(rank)]+1L
  X <- np$asfortranarray(cbind(1,standardized[,columns,drop=FALSE]))
  model <- logistic$GLM(np$array(as.numeric(high_first)),X,family=logistic$families$Binomial())
  fit <- model$fit(maxiter=120L,tol=1e-10)
  stopifnot(reticulate::py_to_r(fit$converged))
  probability <- array_from_file(sigmoid(np$dot(X,fit$params)))
  a <- high_first*(1-probability)
  b <- (!high_first)*probability
  normalization <- function(w) as.numeric(reticulate::py_to_r(np$sum(np$array(w))))
  a <- a/normalization(a)
  b <- b/normalization(b)
  mass <- (a+b)/2
  stopifnot(max(abs(crossprod(a-b,standardized)))<1e-5,1/sum(mass^2)>=100)
  mass
}
