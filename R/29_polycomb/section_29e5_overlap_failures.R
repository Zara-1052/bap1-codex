# 29_polycomb/section_29e5_overlap_failures.R
# What prevented the first forecast and the held-out response comparison from finishing?
# Unit    one attempted upper-versus-lower match with no adequate overlap
# Inputs  29e1 and 29e3 failed comparisons, 29d1 sites and the original statistical software
# Outputs 29_polycomb/tables/matching/ historical warnings, effective support and earlier stopping rules
# From research/R in mariner_env run
# Rscript 29_polycomb/section_29e5_overlap_failures.R

library(data.table)
setDTthreads(1L)
source("29_polycomb/site_matching.R")
out <- match_root
np <- reticulate::import("numpy",convert=FALSE)
sm <- reticulate::import("statsmodels.api",convert=FALSE)
qr_solver <- reticulate::import("scipy.linalg",convert=FALSE)$qr
expit <- reticulate::import("scipy.special",convert=FALSE)$expit

# 29e5.1  Explain the original perfect-separation warnings ----
# The held-out logistic fits can have fewer effective observations
# than predictors. Small numerical differences then change the exact
# warning. Retain the failure reported by glm.fit and separately use
# the earlier numerical likelihood routine with its original settings.
# These diagnostics never supply an estimate to the main comparison.
failure_report <- function(design,high) {
  x <- np$asfortranarray(design,dtype="float64")
  n <- nrow(design)
  center <- array_from_file(np$sum(x,axis=0L))/n
  deviations <- sweep(design,2L,center,"-")
  squared <- array_from_file(np$sum(np$asfortranarray(deviations^2),axis=0L))
  correction <- array_from_file(np$sum(np$asfortranarray(deviations),axis=0L))^2/n
  spread <- sqrt((squared-correction)/n)
  spread[spread==0] <- 1
  z <- sweep(deviations,2L,spread,"/")
  qr <- qr_solver(np$asfortranarray(z),pivoting=TRUE,mode="economic")
  size <- sum(abs(diag(array_from_file(qr[[1L]])))>1e-8)
  keep <- array_from_file(qr[[2L]])[seq_len(size)]+1L
  model <- cbind(1,z[,keep,drop=FALSE])
  x <- np$asfortranarray(model)
  fit <- sm$GLM(np$array(as.numeric(high)),x,family=sm$families$Binomial())$fit(maxiter=120L,tol=1e-10)
  p <- array_from_file(expit(np$dot(x,fit$params)))
  # The archived warning compares each IRLS fitted residual with zero.
  # Count the first crossing even if a later iteration stops elsewhere.
  path <- reticulate::py_to_r(fit$fit_history[["params"]])
  errors <- vapply(path[-c(1L,2L)],function(beta) {
    max(abs(plogis(as.vector(model%*%beta))-as.numeric(high)))
  },0)
  iteration <- which(errors<=1e-8)[1L]
  hi <- high*(1-p)
  lo <- (!high)*p
  smaller <- min(sum(hi),sum(lo))
  worst <- max(abs(crossprod(hi/sum(hi)-lo/sum(lo),z)))
  current <- if (!is.na(iteration)) "perfect separation" else if (smaller<1e-7) "too little support" else
                if (!is.finite(worst) || worst>=1e-5) "failed covariate balance" else "passed"
  data.table(n=n,rank=size,iterations=length(errors),first_warning=iteration,
             smaller_total=smaller,largest_smd=worst,reason=current,
             initial_assertion=is.finite(worst) && worst<1e-5,
             validated_support=smaller>=1e-7,final_support=current=="passed")
}

# 29e5.2  Construct each matrix without reading the archived failures ----
# Repeat elementary logarithms in the earlier precision. No chromosome,
# cutoff or feature is changed. Only fits rejected by the R analysis
# are inspected here, including the rejected reverse comparison.
failed <- list()
for (scope in c("training","holdout","all")) {
  d <- matching_population(scope)
  d[,lnwidth:=array_from_file(np$log1p(as.numeric(width)))]
  d[,lnref:=array_from_file(np$log1p(as.numeric(round(expm1(lnref)))))]
  d[,lntss:=array_from_file(np$log1p(as.numeric(tss_dist)))]
  prior <- fread(file.path(out,paste0("branch_",scope,"_support.tsv")),na.strings=c("NA",""))
  if ("reason" %in% names(prior)) {
    for (i in which(!is.na(prior$reason))) {
      group <- prior$grouping[i]
      mode <- prior$mode[i]
      arms <- outer_quarters(d,group)
      design <- response_covariates(arms$d,mode,group)
      failed[[length(failed)+1L]] <- cbind(data.table(scope,test="branch",score=group,mode,native=prior$reason[i]),
                                            failure_report(design,arms$high))
    }
  }
  candidates <- fread(file.path(out,paste0("forecast_",scope,"_main_unsupported.tsv")))
  for (i in seq_len(nrow(candidates))) {
    score <- candidates$score[i]
    mode <- candidates$mode[i]
    arms <- outer_quarters(d,score,TRUE)
    design <- candidate_covariates(arms$d,mode,score)
    failed[[length(failed)+1L]] <- cbind(data.table(scope,test="forecast",score,mode,native=candidates$reason[i]),
                                         failure_report(design,arms$high))
  }
}
failures <- rbindlist(failed)
print(failures[,.(scope,test,score,mode,first_warning,smaller_total,largest_smd,reason)])
write_precise(failures,file.path(out,"overlap_failures.tsv"))

# 29e5.3  Preserve the two stopping points instead of substituting a fit ----
# The earliest forecast stopped at the weighted-balance assertion.
# The held-out reverse comparison stopped before normalization because
# one unnormalized arm had almost no mass. Subsequent releases record
# absence of support and evaluate the other comparisons.
print(failures[(scope=="training" & test=="forecast" & score=="e_z_c" & mode=="joint") | test=="branch"])
cat("Saved numerical support and attempted releases under",out,"\n")
