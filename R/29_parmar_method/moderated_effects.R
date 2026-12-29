# 29_parmar_method/moderated_effects.R
# Supply one region per row, one library per column, the explicit
# sample design and the direction to test. Keep input weights for
# voom. No rows are hidden by ranking or a significance threshold.
moderated_effect <- function(y,design,contrast,trend=FALSE) {
  fit <- limma::lmFit(y,design)
  compared <- limma::contrasts.fit(fit,contrast)
  result <- limma::eBayes(compared,trend=trend,robust=FALSE)
  p <- result$p.value[,1]
  # Full-data BH correction is done separately in each fit, with
  # missing tests handled by p.adjust as in limma's topTable.
  data.table(logFC=as.vector(result$coefficients[,1]),AveExpr=result$Amean,
        t=as.vector(result$t[,1]),P.Value=as.vector(p),adj.P.Val=as.vector(p.adjust(p,"BH")),
        residual_df=result$df.residual,prior_df=result$df.prior,s2_prior=result$s2.prior,
        posterior_variance=result$s2.post,total_df=result$df.total,
        se=result$stdev.unscaled[,1]*sqrt(result$s2.post))
}

# Two distinct effect definitions enter the study. The geometric
# contrast is estimated on observed log2 values. The plotted ratio
# retains zeroes when averaging intensities on the original scale.
log_signal <- function(x) {
  log2_x <- log2(x)
  log2_x[!is.finite(log2_x)] <- NA_real_
  log2_x
}
log_ratio_of_means <- function(x,positive) {
  log2(rowMeans(x[,positive,drop=FALSE])/rowMeans(x[,!positive,drop=FALSE]))
}
