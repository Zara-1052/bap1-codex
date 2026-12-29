# 65_gst_genes/section_65gg18b_score_ties.R
# Can identical predictors acquire different AUC ranks in the last row of a matrix?
# Unit    A standardized predictor combination and one case-control rank comparison.
# Inputs  65gg18 exported-precision designs. NumPy supplies the historical BLAS,
#         weighted least-squares solver and SVD, with one thread.
# Outputs 65_gst_genes/tables/{audit_predictions.rds,audit_auc.tsv,
#         audit_irls.tsv,split_ties.tsv,common_score.tsv,section*_model_reproduction.tsv}.
# From research/R on EC2 in mariner_env with one BLAS thread run
# Rscript 65_gst_genes/section_65gg18b_score_ties.R

source("65_gst_genes/gene_inputs.R")
source("65_gst_genes/prediction_models.R")
models <- query_genes("predictor_fits.rds")
np <- reticulate::import("numpy",convert=FALSE)
print(reticulate::py_to_r(np[["__version__"]]))
precision <- 1e-8
maximum <- 100L
# NumPy concatenated a single predictor to the intercept in row-major
# order. Multiple predictors came from a column-major data frame.
layout <- function(x) if (ncol(x)==2L) "C" else "F"
to_numeric <- function(x) as.numeric(reticulate::py_to_r(x))

# 1. Recover the historical binomial fit. Starting probabilities are
# 0.25 and 0.75. Each iteration uses the derivative of the logit and
# the inverse variance of its working response. The historical fit
# used an absolute threshold on the deviance change.
binomial_irls <- function(design,response) {
  y <- as.numeric(response)
  x <- np$array(design,dtype="float64",order=layout(design))
  stopifnot(all(y %in% c(0,1)),nrow(design)==length(y))
  deviance <- function(p) -2*sum(log(ifelse(y==1,p,1-p)))
  p <- (y+.5)/2
  eta <- to_numeric(np$log(p/(1-p)))
  previous <- deviance(p)
  history <- list()
  for (step in seq_len(maximum)) {
    bounded <- pmax(.Machine$double.eps,pmin(1-.Machine$double.eps,p))
    variance <- bounded*(1-bounded)
    derivative <- 1/variance
    weight <- 1/(derivative^2*variance)
    z <- eta+derivative*(y-p)
    weighted_design <- np$array(design*sqrt(weight),dtype="float64",order=layout(design))
    weighted_response <- z*sqrt(weight)
    solved <- np$linalg$lstsq(weighted_design,weighted_response,rcond=-1L)
    beta <- solved[[0L]]
    eta <- to_numeric(np$dot(x,beta))
    p <- 1/(1+to_numeric(np$exp(-eta)))
    current <- deviance(p)
    change <- abs(previous-current)
    history[[step]] <- data.frame(step,deviance=current,change)
    if (change<=precision) break
    previous <- current
  }
  stopifnot(change<=precision)
  # The final fit reuses the last weighted system, inverting singular
  # values above 1e-15 times the largest. Preserve that reduction order.
  sv <- np$linalg$svd(weighted_design,full_matrices=FALSE)
  s <- to_numeric(sv[[1L]])
  inv <- ifelse(s>max(s)*1e-15,1/s,0)
  right <- np$transpose(sv[[2L]])
  left <- np$multiply(matrix(inv,ncol=1L),np$transpose(sv[[0L]]))
  coefficient <- np$dot(np$dot(right,left),weighted_response)
  linear <- to_numeric(np$matmul(x,coefficient))
  list(coefficients=to_numeric(coefficient),linear=linear,
       probability=1/(1+to_numeric(np$exp(-linear))),history=do.call(rbind,history))
}
example <- models$baseline_hmc_and_ATAC$audit
fitted <- binomial_irls(example$design,example$target)
print(fitted$history)
print(tail(data.frame(gene=example$gene,case=example$target,score=fitted$linear)))

# 2. Use the exact covariate tuple, without rounding, to identify repeats.
# A row in the scalar tail of a vectorized product can differ by one unit
# of the last place from an identical row earlier in the multiplication.
# Score one record per distinct tuple and map back for the corrected AUC.
score_ties <- function(d,fit) {
  x <- d$design
  key <- do.call(paste,c(lapply(as.data.frame(x),function(z) sprintf("%a",z)),sep="|"))
  first <- match(key,key)
  shared <- fit$linear[first]
  split <- unique(key[fit$linear!=shared])
  indices <- which(key %in% split)
  detail <- data.frame(row=indices,gene=d$gene[indices],positive=d$target[indices],
       original=fit$linear[indices],common=shared[indices],row_of_first=first[indices])
  list(key=first,common=shared,examples=detail)
}
print(score_ties(example,fitted)$examples)

# 3. Preserve both rank calculations. Scoring each combination once
# enforces the documented half credit for otherwise identical inputs.
outputs <- steps <- examples <- summaries <- list()
for (name in names(models)) {
  d <- models[[name]]$audit
  fit <- binomial_irls(d$design,d$target)
  tied <- score_ties(d,fit)
  area <- auc_ranks(fit$linear,d$target)
  corrected <- auc_ranks(tied$common,d$target)
  outputs[[name]] <- list(gene=d$gene,target=d$target,fit=fit,first=tied$key,common=tied$common)
  steps[[name]] <- data.frame(model=name,fit$history)
  if (nrow(tied$examples)) examples[[name]] <- data.frame(model=name,tied$examples)
  summaries[[name]] <- data.frame(model=name,n=length(d$target),n_positive=sum(d$target),
     AUC=area,standardized_coefficients=paste(sprintf("%s=%.6g",colnames(d$design)[-1],
                                             fit$coefficients[-1]),collapse=","),
     native_R=d$area,corrected_AUC=corrected,affected_genes=nrow(tied$examples),
     distinct_predictors=length(unique(tied$key)),different_scores=length(unique(fit$linear)))
}
scores <- do.call(rbind,summaries)
print(scores)
write_precise(scores[scores$model %in% names(change_h),1:5],
              file.path(gene_out,"section23_model_reproduction.tsv"))
write_precise(scores[scores$model %in% names(increase_m),1:5],
              file.path(gene_out,"section24_model_reproduction.tsv"))
write_precise(scores,file.path(gene_out,"audit_auc.tsv"))
write_precise(do.call(rbind,steps),file.path(gene_out,"audit_irls.tsv"))
write_precise(do.call(rbind,examples),file.path(gene_out,"split_ties.tsv"))
write_precise(scores[c("model","n","corrected_AUC","affected_genes")],file.path(gene_out,"common_score.tsv"))
saveRDS(outputs,file.path(gene_out,"audit_predictions.rds"))
cat("Saved the historical rank calculations and their tied-score counterparts in",gene_out,"\n")
