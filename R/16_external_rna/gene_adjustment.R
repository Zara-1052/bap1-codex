# 16_external_rna/gene_adjustment.R
# Common-gene adjustment and out-of-chromosome prediction in 16o onward.
source("14_perturbations/library_scores.R")

# Fit several outcomes on the same covariate matrix. Retain the smallest
# norm solution, including when a held-out chromosome empties a category.
least_squares <- function(x,y) {
  d <- svd(x)
  keep <- d$d > max(dim(x))*.Machine$double.eps*max(d$d)
  beta <- d$v[,keep,drop = FALSE] %*% (crossprod(d$u[,keep,drop = FALSE],y)/d$d[keep])
  rownames(beta) <- colnames(x)
  beta
}

# The same columns remove baseline and state from Bap1 and each external
# change. Keep genomic labels for the paired uncertainty calculation.
adjust_changes <- function(genes,columns,design) {
  y <- as.matrix(genes[columns])
  stopifnot(nrow(design) == nrow(genes),all(is.finite(design)),all(is.finite(y)))
  coefficient <- least_squares(design,y)
  residual <- y-design %*% coefficient
  data.frame(residual,gid = genes$gid,block = genes$block,check.names = FALSE)
}

# Fit only on the remaining chromosomes and predict every held-out gene.
# Negative R² is possible. Reference error uses the measured overall mean.
predict_chromosomes <- function(design,outcome,chromosome) {
  fitted <- rep(NA_real_,length(outcome))
  for (chr in sort(unique(chromosome),method = "radix")) {
    test <- chromosome == chr
    beta <- least_squares(design[!test, ,drop = FALSE],outcome[!test])
    fitted[test] <- drop(design[test, ,drop = FALSE] %*% beta)
  }
  stopifnot(all(is.finite(fitted)))
  list(prediction = fitted,r2 = 1-sum((outcome-fitted)^2)/sum((outcome-mean(outcome))^2),
       pearson = cor(outcome,fitted))
}

# Deciles of Bap1 control expression and span, plus continuous log2
# external baselines. One dummy per non-reference level, with an intercept.
baseline_design <- function(data,external) {
  controls <- as.matrix(data[external])
  cbind(const = 1,adjustment_bins(data),log2(controls+1))
}

# Remove the mean before normalizing so that overall library amplitude
# cancels. Each signature has unit sum of absolute gene weights.
response_weights <- function(x) {
  centered <- x-mean(x)
  if (sum(abs(centered)) == 0) stop("Constant gene response")
  centered/sum(abs(centered))
}
