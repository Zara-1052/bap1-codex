# 65_gst_genes/historical/section_65gg18d_initial_optimizer.R
# How sensitive was the original optimizer stop to derivative calculation?
# Unit    One logistic coefficient vector and its largest residual gradient.
# Inputs  65gg18 standardized predictors. The failed source revision was not retained.
# Outputs 65_gst_genes/historical/optimizer_attempts.tsv.
# From research/R run
# Rscript 65_gst_genes/historical/section_65gg18d_initial_optimizer.R

source("65_gst_genes/gene_inputs.R")
models <- query_genes("predictor_fits.rds")
folder <- "65_gst_genes/historical"
results <- list()
# The failure log preserves BFGS and the gradient guard but no start,
# line-search controls or loss implementation. This sensitivity starts
# at zero and uses the unpenalized sum of negative log likelihoods.
for (name in c("baseline_hmc","baseline_K119ub","both")) {
  d <- models[[name]]$audit
  x <- d$design
  y <- d$target
  loss <- function(beta) {
    z <- as.numeric(x %*% beta)
    sum(pmax(z,0)-z*y+log1p(exp(-abs(z))))
  }
  score <- function(beta) as.numeric(crossprod(x,plogis(x %*% beta)-y))
  for (kind in c("finite_difference","analytic")) {
    fit <- optim(rep(0,ncol(x)),loss,gr=if (kind=="analytic") score else NULL,
                 method="BFGS",control=list(reltol=1e-12,maxit=100L))
    gradient <- max(abs(score(fit$par)))
    results[[paste(name,kind)]] <- data.frame(model=name,kind,solver_converged=fit$convergence==0,
       max_gradient=gradient,passes_original_guard=fit$convergence==0 | gradient<1e-4,
       max_coefficient_difference=max(abs(fit$par-d$coefficients)))
  }
}
result <- do.call(rbind,results)
print(result)
write_precise(result,file.path(folder,"optimizer_attempts.tsv"))
cat("Saved the alternative optimizer sensitivities to",folder,"\n")
