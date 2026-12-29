# Isolate the archived limma computations in memory. No observed
# output is used as an R section input. Only the archived scripts
# below are executed. The worksheet and signal tables are read from
# their original locations. All writes go to a new private directory.
# Capture each model input and its unranked table before TSV formatting.
replay_models <- function(script,args) {
  root <- "../reviews/opus_audit/parmar_method"
  known <- c("code/reverse_engineer_parmar_limma.R","code/parmar_limma_scales.R",
             "verify/code/s3_limma_check.R","verify/code/limma_verify.R","verify/code/fragment_limma.R")
  stopifnot(script %in% known)
  source_text <- readLines(file.path(root,script))
  sandbox <- new.env(parent=globalenv())
  sandbox$commandArgs <- function(...) args
  tables <- list()
  fits <- list()
  sandbox$lmFit <- function(object,design,...) {
    sub <- if (inherits(object,"EList")) object$E else object
    fits[[length(fits)+1L]] <<- list(x=sub,design=design,
                 weights=if (inherits(object,"EList")) object$weights else NULL)
    limma::lmFit(object,design,...)
  }
  sandbox$topTable <- function(fit,...) {
    result <- limma::topTable(fit,...)
    tables[[length(tables)+1L]] <<- data.table(logFC=result$logFC,
      AveExpr=result$AveExpr,t=result$t,P.Value=result$P.Value,adj.P.Val=result$adj.P.Val,
      residual_df=fit$df.residual,prior_df=fit$df.prior,s2_prior=fit$s2.prior,
      posterior_variance=fit$s2.post,total_df=fit$df.total,
      se=fit$stdev.unscaled[,1]*sqrt(fit$s2.post))
    result
  }
  cat(script,"\n")
  eval(parse(text=source_text),envir=sandbox)
  stopifnot(length(fits)==length(tables))
  list(tables=tables,fits=fits)
}

# Numerical precision accounts for floating-point text exports and the
# same limma estimators run on independently decoded measurements.
# Require identical direction, group, zero and significance decisions.
compare_model <- function(id,fresh,model,expected,fields,terms=names(expected),
                          abs_error=2e-10,rel_error=1e-10) {
  stopifnot(nrow(fresh)==nrow(expected))
  bounds <- list(logFC=0,t=0,adj.P.Val=.05)
  compare_tables(id,cbind(fields,fresh[,..terms]),cbind(fields,expected[,..terms]),
       names(fields),setdiff(terms,"residual_df"),abs_error,rel_error,thresholds=bounds)
  if (!is.null(model)) {
    stopifnot(identical(dim(model$actual),dim(model$reference)),
       all(is.na(model$actual)==is.na(model$reference)))
    errors <- abs(model$actual-model$reference)
    if (max(errors,na.rm=TRUE)>abs_error) {
      print(which(errors==max(errors,na.rm=TRUE),arr.ind=TRUE)[1,])
      stop("Mismatch in log-input matrix ",id)
    }
    cat(id,"log-value inputs",length(errors),"maximum",max(errors,na.rm=TRUE),"\n")
  }
}
