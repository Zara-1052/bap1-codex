# 58_evoc/scale_fits.R
# A fold matrix describes full data and each leave-one-chromosome-out
# analysis. Columns denote tested chromosomes. For each such test the
# training matrix excludes that chromosome as well as the outer omission.
folds <- rbind(rep(1,19),1-diag(19))
chromosome_grams <- function(x,y,ch) {
  z <- cbind(x,y)
  by_chrom <- split(seq_along(ch),factor(ch,levels=1:19))
  lapply(by_chrom,function(i) crossprod(z[i,,drop=FALSE]))
}
train_factors <- function(x,y,ch) {
  stopifnot(ncol(x)==7,ncol(y)==4)
  # y columns are control F, mutant F, control M, mutant M.
  gram <- chromosome_grams(x,y,ch)
  ratio <- profile <- matrix(0,20,19)
  for (i in seq_len(20)) {
    total <- Reduce("+",gram[folds[i,]>0])
    for (j in seq_len(19)) {
      train <- total-folds[i,j]*gram[[j]]
      slopes <- solve(train[1:7,1:7],train[1:7,8:11])["A",]
      control <- mean(slopes[c(1,3)])
      stopifnot(control>.05,train[8,10]>0)
      ratio[i,j] <- mean(slopes[c(2,4)])/control
      profile[i,j] <- (train[8,11]+train[9,10])/(2*train[8,10])
    }
  }
  list(A=ratio,profile=profile,original=matrix(1,20,19))
}

# Refit the whole regression with a different control multiplier
# for each test chromosome. Return the coefficient on DNMT3A.
after_scale <- function(gram,scale) {
  x <- vapply(gram,function(z) c(z[1:7,1:7]),numeric(49))
  control <- vapply(gram,function(z) z[1:7,8],numeric(7))
  mutant <- vapply(gram,function(z) z[1:7,9],numeric(7))
  terms <- folds%*%t(mutant)-(folds*scale)%*%t(control)
  xtx <- folds%*%t(x)
  vapply(1:20,function(i) solve(matrix(xtx[i,],7,7),terms[i,])[2],0)
}

# Products of different samples only. Units are squared percentage
# points. Each denominator is a count of strong sites in that fold.
age_products <- function(ch,y,sign) {
  x <- (y[,,1,"T"]+y[,,2,"T"])/2
  result <- list()
  for (field in c("T","H","M")) {
    gap <- (y[,,1,field]-y[,,2,field])*sign
    observed <- (x[,2]-x[,1])*gap[,3]
    basis <- (x[,3]-x[,1])*gap[,2]+(x[,2]-x[,3])*gap[,1]
    check <- (x[,2]-x[,1])*(gap[,3]-gap[,2])-(gap[,2]-gap[,1])*(x[,3]-x[,2])
    stopifnot(max(abs(observed-basis-check))<1e-8)
    result[[paste0("observed_",field)]] <- observed
    result[[paste0("basis_",field)]] <- basis
  }
  rows <- rowsum(cbind(as.matrix(as.data.frame(result)),n=1),ch)
  out <- matrix(0,19,ncol(rows),dimnames=list(NULL,colnames(rows)))
  out[as.integer(rownames(rows)),] <- rows
  out
}
