# 65_gst_genes/prediction_models.R
# Match the predictor sets used to audit 5hmCG and 5mCG calls. These
# descriptive comparisons use the same observations to fit and score.
change_h <- list(baseline_hmc="wt_hmc",baseline_K119ub="gb_ctrl_signal",
                 both=c("wt_hmc","gb_ctrl_signal"))
increase_m <- list(
  baseline_K119ub_and_ATAC_and_density=c("k119ub","atac_count","cpg_density"),
  baseline_hmc_and_ATAC=c("baseline_hmc","atac_count"),baseline_K119ub_only="k119ub",
  full=c("k119ub","atac_count","cpg_density","baseline_mc","baseline_hmc","log_gene_length","log_expression"))

# The probability of ranking a case above a control gives half credit
# to ties. For each positive score its rank includes one copy of itself.
auc_ranks <- function(score,positive) {
  stopifnot(is.logical(positive),all(is.finite(score)),!anyNA(positive))
  n <- sum(positive)
  m <- sum(!positive)
  (sum(rank(score,ties.method="average")[positive])-n*(n+1)/2)/(n*m)
}

# The audit scales by population standard deviations. Fit the
# logit with an intercept. Save the exact matrix, labels and score.
standard_logit <- function(d,target,predictors) {
  x <- as.matrix(d[predictors])
  y <- d[[target]]
  stopifnot(all(is.finite(x)),all(c(FALSE,TRUE) %in% y),!anyNA(y))
  centered <- sweep(x,2,colMeans(x),"-")
  sd_pop <- sqrt(colMeans(centered^2))
  stopifnot(all(sd_pop>0))
  design <- cbind(intercept=1,sweep(centered,2,sd_pop,"/"))
  fit <- glm.fit(design,as.numeric(y),family=binomial(),
                 control=glm.control(epsilon=1e-12,maxit=100))
  stopifnot(fit$converged,fit$rank==ncol(design))
  score <- as.numeric(design %*% coef(fit))
  list(gene=d$gene,design=design,target=y,coefficients=coef(fit),
       mean=colMeans(x),sd=sd_pop,linear=score,probability=plogis(score),
       area=auc_ranks(score,y))
}
