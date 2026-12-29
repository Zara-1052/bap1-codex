# 72_tet_changes/held_chromosome.R
# Leave the entire target chromosome out of each regression. Both
# scaling operations are estimated using only the training chromosomes.

# Quadratic terms are in feature order with i <= j, after scaling
# the original columns. This includes squares and pairwise products,
# with the intercept fitted separately by centering the response.
ridge_design <- function(x,degree) {
  if (degree==1L) return(x)
  stopifnot(degree==2L)
  pairs <- do.call(rbind,lapply(seq_len(ncol(x)),function(i) cbind(i,i:ncol(x))))
  extra <- x[,pairs[,1],drop=FALSE]*x[,pairs[,2],drop=FALSE]
  colnames(extra) <- paste(colnames(x)[pairs[,1]],colnames(x)[pairs[,2]],sep=" * ")
  cbind(x,extra)
}

# Fit one or more response columns with the same ridge penalty.
# Return predictions only for rows on the chromosome left out,
# along with the scaling factors and coefficients for inspection.
ridge_fold <- function(features,response,training,degree,penalty) {
  x <- as.matrix(features)
  y <- as.matrix(response)
  stopifnot(nrow(x)==nrow(y),any(training),any(!training),all(is.finite(x)),all(is.finite(y)))
  avg <- colMeans(x[training, ,drop=FALSE])
  centered <- sweep(x,2,avg,"-")
  scale <- sqrt(colMeans(centered[training, ,drop=FALSE]^2))
  scale[scale==0] <- 1
  z <- ridge_design(sweep(centered,2,scale,"/"),degree)
  za <- colMeans(z[training, ,drop=FALSE])
  ya <- colMeans(y[training, ,drop=FALSE])
  design <- sweep(z[training, ,drop=FALSE],2,za,"-")
  outcome <- sweep(y[training, ,drop=FALSE],2,ya,"-")
  # Minimize residual sum of squares plus penalty * sum(beta^2).
  # An unpenalized intercept is restored in the observed units.
  system <- crossprod(design)+diag(penalty,ncol(design))
  upper <- chol(system)
  beta <- backsolve(upper,forwardsolve(t(upper),crossprod(design,outcome)))
  intercept <- ya-drop(za %*% beta)
  yhat <- sweep(z[!training, ,drop=FALSE] %*% beta,2,intercept,"+")
  list(prediction=yhat,center=avg,scale=scale,beta=beta,intercept=intercept,
       train_n=sum(training),test_n=sum(!training))
}

# The base model predicts both perturbations from normal features.
# The additional model uses the observed Tet change on the same
# dyad half as the Bap1 response, including for held chromosomes.
hold_out_chromosomes <- function(features,pcKO,baKO,chrom,degree,penalty) {
  observed <- cbind(pcKO,baKO)
  extended <- data.frame(features,pcKO)
  prediction <- matrix(NA_real_,length(chrom),3L,dimnames=list(NULL,c("pc_pred","ba_pred","ba_extended")))
  models <- list()
  for (chr in sort(unique(chrom),method="radix")) {
    train <- chrom!=chr
    base <- ridge_fold(features,observed,train,degree,penalty)
    plus <- ridge_fold(extended,observed[,"baKO",drop=FALSE],train,degree,penalty)
    prediction[!train, ] <- cbind(base$prediction,plus$prediction)
    base$prediction <- plus$prediction <- NULL
    models[[chr]] <- list(normal=base,with_tet=plus)
  }
  stopifnot(all(is.finite(prediction)))
  list(estimates=data.frame(observed,prediction),models=models)
}
