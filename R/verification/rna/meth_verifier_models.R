# Match all raw model components against the verifier in its original
# loop order. Matrix row names differ across readers. Numeric row order
# and every design entry are checked directly.
source("verification/rna/meth_context_checks.R")
verifier_fits <- function(models,tag) {
  reference <- file.path(capture4,"verify",tag)
  paths <- sort(list.files(reference,pattern="^fit_[0-9]+[.]rds$",full.names=TRUE))
  stopifnot(length(paths)==length(models))
  fields <- list()
  for (i in seq_along(paths)) {
    old <- readRDS(paths[i])
    fresh <- models[[i]]
    if (tag=="v8d" && i %in% c(1,3)) {
      fit <- fresh$tests
      valid <- !is.na(fit$beta)
      diagnostics <- fresh$diagnostics
      fresh <- list(method="edgeR",design=diagnostics$design,beta=fit$beta[valid],p=fit$p[valid],
                    prior=diagnostics$prior,dispersion=diagnostics$dispersion,
                    offset=matrix(diagnostics$offset[1],nrow(old$offset),ncol(old$offset)))
    }
    for (field in names(old)) {
      name <- paste(tag,i,field)
      a <- fresh[[field]]
      b <- old[[field]]
      if (field=="offset") {
        a <- as.matrix(a)
        b <- as.matrix(b)
      }
      fields[[name]] <- part4(name,a,b,sign_test=field=="beta",cut=if(field=="p") c(.001,.05) else NULL)
    }
  }
  fields
}
