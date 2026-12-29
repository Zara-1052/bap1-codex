# 65_gst_genes/historical/section_65gg18e_solver_guard.R
# Historical sensitivity. Can a precision stop occur with almost unchanged gene rankings?
# Unit    One model of a 5hmCG change and an individual prediction
# Inputs  65gg18 common predictors, outcomes and native GLM coefficients
# Outputs 65_gst_genes/historical/{solver_guard,solver_coefficients,solver_order_changes}.tsv
# From research/R in mariner_env with one BLAS thread run
# Rscript 65_gst_genes/historical/section_65gg18e_solver_guard.R

source("65_gst_genes/gene_inputs.R")
source("65_gst_genes/prediction_models.R")
models <- query_genes("predictor_fits.rds")
out <- "65_gst_genes/historical"
np <- reticulate::import("numpy",convert=FALSE)
scipy <- reticulate::import("scipy",convert=FALSE)
solver <- reticulate::import("scipy.optimize",convert=FALSE)
special <- reticulate::import("scipy.special",convert=FALSE)
number <- function(x) as.numeric(reticulate::py_to_r(x))
guard_limit <- 1e-4
cat("SciPy",reticulate::py_to_r(scipy[["__version__"]]),"\n")

# 65gg18e.1  Interpret the two parts of the original assertion separately
# The original log records BFGS, an optimizer precision error and a
# 10^-4 gradient cutoff. The prior objective implementation and solver
# options are missing. Use a zero start, stable summed negative log
# likelihood and the installed SciPy defaults. These are explicit
# alternatives, separate from the recovered GLM in 65gg18b.
fit_one <- function(d,derivative) {
  matrix_order <- if (ncol(d$design)==2L) "C" else "F"
  x <- np$array(d$design,dtype="float64",order=matrix_order)
  y <- np$array(as.numeric(d$target),dtype="float64")
  objective <- function(beta) {
    value <- np$matmul(x,beta)
    terms <- np$subtract(np$logaddexp(0,value),np$multiply(y,value))
    number(np$sum(terms))
  }
  gradient <- function(beta) {
    value <- np$matmul(x,beta)
    residual <- np$subtract(special$expit(value),y)
    np$matmul(np$transpose(x),residual)
  }
  start <- rep(0,ncol(d$design))
  result <- if (derivative=="analytic") {
    solver$minimize(objective,start,jac=gradient,method="BFGS")
  } else solver$minimize(objective,start,method="BFGS")
  success <- reticulate::py_to_r(result$success)
  reported <- number(result$jac)
  evaluated <- number(gradient(result$x))
  beta <- number(result$x)
  scores <- number(np$matmul(x,result$x))
  former_rank <- rank(d$linear,ties.method="average")
  rank_now <- rank(scores,ties.method="average")
  changed <- which(former_rank!=rank_now)
  fit <- data.frame(derivative,rows=nrow(d$design),positive=sum(d$target),
      iterations=number(result$nit),evaluations=number(result$nfev),
      success=success,message=reticulate::py_to_r(result$message),
      solver_max_gradient=max(abs(reported)),analytic_max_gradient=max(abs(evaluated)),
      passes_guard=success || max(abs(reported))<guard_limit,
      change_max_coefficient=max(abs(beta-d$coefficients)),changed_ranks=length(changed),
      changed_half_probability=sum((scores>=0)!=(d$linear>=0)),
      auc=auc_ranks(scores,d$target),glm_auc=d$area)
  coefficients <- data.frame(term=colnames(d$design),derivative,beta,glm=d$coefficients,
                             solver_gradient=reported,analytic_gradient=evaluated)
  detail <- data.frame(derivative=rep(derivative,length(changed)),
             gene=d$gene[changed],positive=d$target[changed],glm_rank=former_rank[changed],
             rank=rank_now[changed],glm_score=d$linear[changed],score=scores[changed])
  list(fit=fit,coefficients=coefficients,changes=detail)
}

# 65gg18e.2  Compare one predictor first, then both predictors
# A shift in the intercept can leave score order unchanged. Record
# both the order and the fitted classification at probability 0.5.
initial <- fit_one(models$baseline_hmc$audit,"finite_difference")
print(initial$fit)
results <- list()
for (name in names(change_h)) {
  for (method in c("finite_difference","analytic")) {
    key <- paste(name,method)
    result <- if (name=="baseline_hmc" && method=="finite_difference") initial else
                 fit_one(models[[name]]$audit,method)
    results[[key]] <- lapply(result,function(d) data.frame(model=rep(name,nrow(d)),d,row.names=NULL))
  }
}
collect <- function(field) do.call(rbind,lapply(results,"[[",field))
fits <- collect("fit")
print(fits[c("success","solver_max_gradient","analytic_max_gradient",
             "passes_guard","changed_ranks","auc","glm_auc")])
write_precise(fits,file.path(out,"solver_guard.tsv"))
write_precise(collect("coefficients"),file.path(out,"solver_coefficients.tsv"))
write_precise(collect("changes"),file.path(out,"solver_order_changes.tsv"))
cat("Saved alternative BFGS fits and all changed ranks to",out,"\n")
