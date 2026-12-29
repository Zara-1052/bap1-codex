# 56_strand_audit/strand_bias.R
# Measure agreement of stable-window coverage profiles in opposite
# halves of the genome and separate simple base effects from the A score.
source("56_strand_audit/word_regression.R")
# With positive coverage counted once per strand per dyad, add the
# reverse-complement word in the opposite role. A half-count on
# each side ensures a finite log ratio even for an absent orientation.
coverage_profile <- function(plus,minus,opposite) {
  log((plus+minus[opposite]+.5)/(minus+plus[opposite]+.5))
}
stable_profiles <- function(data,train,motifs) {
  sums <- list()
  for (id in c("c","m")) {
    delta <- colSums(data[[paste0(id,"asym")]][train,,drop=FALSE])
    mass <- colSums(data[[paste0(id,"strand")]][train,,drop=FALSE])
    sums[[id]] <- cbind(plus=(mass+delta)/2,minus=(mass-delta)/2)
  }
  by_sample <- list(paired=sums$c+sums$m,control=sums$c,mutant=sums$m)
  sapply(by_sample,function(q) coverage_profile(q[,"plus"],q[,"minus"],motifs$opposite))
}
# The response y is already a *sum* within words. For projecting
# the A score itself, form the corresponding sum as w times A.
fit_profile <- function(x,w,y) as.vector(solve(crossprod(x*w,x),crossprod(x,y)))
score_components <- function(w,y,motifs,uniform,historical=FALSE) {
  d <- cbind(intercept=1,motifs$x)
  nuisance <- d[,c("intercept","B","TM","D1")]
  full <- cbind(nuisance,motifs$positions)
  a <- motifs$x[,"A"]
  target <- if (historical) a else w*a
  coefs <- fit_profile(full,w,target)
  base <- as.vector(motifs$positions%*%tail(coefs,9))
  residual <- a-as.vector(full%*%coefs)
  check <- max(abs(crossprod(full,w*residual)))
  slopes <- tail(fit_profile(cbind(nuisance,base,residual),w,y),2)
  expected <- fit_profile(cbind(d,motifs$positions),w,y)[2]
  if (!historical) stopifnot(check<1e-7,abs(slopes[2]-expected)<1e-9)
  # The same uniform reference can be used for every arm even when
  # the input distribution over words differs greatly between them.
  fixed <- tail(fit_profile(uniform,w,y),2)
  answer <- c(additive=slopes[1],residual=slopes[2],additive_minus_residual=slopes[1]-slopes[2],
         joint=fit_profile(d,w,y)[2],uniform_additive=fixed[1],
         uniform_residual=fixed[2],uniform_contrast=fixed[1]-fixed[2])
  list(values=answer,orthogonality=check,error=slopes[2]-expected)
}
# The pooled and two-mouse coverage controls are learned on the
# opposite chromosomes. The same omitted chromosome must be removed
# from both the training set and the test set.
bias_adjusted <- function(arm,folds,motifs) {
  basic <- cbind(intercept=1,motifs$x)
  effects <- list()
  for (columns in list("paired",c("control","mutant"))) {
    matrices <- lapply(folds,function(fold) {
      x <- cbind(basic,fold$profile[,columns,drop=FALSE])
      w <- colSums(arm$w[fold$test,,drop=FALSE])
      y <- colSums(arm$y[fold$test,,drop=FALSE])
      list(gram=crossprod(x*w,x),rhs=crossprod(x,y))
    })
    fit <- solve(matrices[[1]]$gram+matrices[[2]]$gram,matrices[[1]]$rhs+matrices[[2]]$rhs)
    effects[[length(effects)+1L]] <- unname(fit["A",1])
  }
  setNames(unlist(effects),c("pooled_bias","both_bias"))
}
