# 47_progression/held_genes.R
# Multi-output ridge regression. The penalty and standardization both
# use only the training chromosomes. Columns of y may be percentages
# or binary labels. The latter produce ranking scores, not probabilities.
held_predictions <- function(x,y,chrom,penalty_fraction=.02) {
  x <- as.matrix(x)
  y <- as.matrix(y)
  storage.mode(y) <- "double"
  stopifnot(all(is.finite(x)),all(is.finite(y)),nrow(x)==nrow(y),length(chrom)==nrow(x))
  pred <- matrix(NA_real_,nrow(y),ncol(y),dimnames=dimnames(y))
  coefficients <- list()
  for (chr in paste0("chr",1:19)) {
    test <- chrom==chr
    if (!any(test)) next
    train <- !test
    n <- sum(train)
    center <- colMeans(x[train,,drop=FALSE])
    a <- sweep(x[train,,drop=FALSE],2,center)
    scale <- sqrt(colMeans(a^2))
    scale[scale==0] <- 1
    design <- sweep(a,2,scale,"/")
    intercept <- colMeans(y[train,,drop=FALSE])
    outcomes <- sweep(y[train,,drop=FALSE],2,intercept)
    penalty <- penalty_fraction*n
    U <- chol(crossprod(design)+diag(penalty,ncol(design)))
    slope <- backsolve(U,forwardsolve(t(U),crossprod(design,outcomes)))
    rownames(slope) <- colnames(x)
    held <- sweep(sweep(x[test,,drop=FALSE],2,center),2,scale,"/")
    pred[test,] <- sweep(held %*% slope,2,intercept,"+")
    coefficients[[chr]] <- list(n=n,held=sum(test),penalty=penalty,center=center,scale=scale,
                               intercept=intercept,slope=slope)
  }
  stopifnot(all(is.finite(pred)))
  list(pred=pred,models=coefficients)
}

# The AUC is the fraction of positive-negative pairs in which the
# positive is ranked higher, giving a tied pair half credit.
prediction_scores <- function(y,pred,binary=FALSE) {
  auc <- NA_real_
  if (binary) {
    pos <- y==1
    n <- sum(pos)
    if (n>0 && n<length(y))
      auc <- (sum(rank(pred,ties.method="average")[pos])-n*(n+1)/2)/(n*sum(!pos))
  }
  data.frame(q2=1-sum((y-pred)^2)/sum((y-mean(y))^2),rho=cor(y,pred,method="spearman"),auc)
}
