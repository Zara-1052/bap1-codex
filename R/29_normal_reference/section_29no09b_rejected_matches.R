# 29_normal_reference/section_29no09b_rejected_matches.R
# Are rejected age comparisons separated, unbalanced or concentrated in too few observations?
# Unit    one rejected quarter assignment and its unpenalized logistic iterations
# Inputs  29no06 measurement scales, 29no09 failed designs, previous likelihood solver in astra
# Outputs 29_normal_reference/tables/ rejection_diagnostics.tsv and iteration history
# From research/R in mariner_env run
# Rscript 29_normal_reference/section_29no09b_rejected_matches.R

library(data.table)
setDTthreads(1L)
source("29_normal_reference/age_matching.R")
out <- normal_root
panels <- readRDS(file.path(out,"population_profiles.rds"))
attempts <- readRDS(file.path(out,"quarter_assignments.rds"))
failures <- fread(file.path(out,"normal_matched_unsupported.tsv"))
key <- c("population","scale","rule","P12","P94")
np <- reticulate::import("numpy",convert=FALSE)
sm <- reticulate::import("statsmodels.api",convert=FALSE)
pivot <- reticulate::import("scipy.linalg",convert=FALSE)$qr
expit <- reticulate::import("scipy.special",convert=FALSE)$expit

# 29no09b.1  Reconstruct the original solver's stopping signal ----
# An unsupported comparison may elicit different warnings in
# different numerical solvers. Use the older likelihood engine
# only on rejected designs from 09. None of its estimates enter
# the supported comparisons. Retain every residual maximum.
solver_trace <- function(x,high) {
  n <- nrow(x)
  center <- array_from_file(np$sum(np$asfortranarray(x),axis=0L))/n
  centered <- sweep(x,2L,center,"-")
  squares <- array_from_file(np$sum(np$asfortranarray(centered^2),axis=0L))
  correction <- array_from_file(np$sum(np$asfortranarray(centered),axis=0L))^2/n
  sd <- sqrt((squares-correction)/n)
  sd[sd==0] <- 1
  z <- sweep(centered,2L,sd,"/")
  q <- pivot(np$asfortranarray(z),mode="economic",pivoting=TRUE)
  rank <- sum(abs(diag(array_from_file(q[[1L]])))>1e-8)
  keep <- array_from_file(q[[2L]])[seq_len(rank)]+1L
  model <- cbind(1,z[,keep,drop=FALSE])
  matrix <- np$asfortranarray(model)
  fit <- sm$GLM(np$array(as.numeric(high)),matrix,family=sm$families$Binomial())$fit(maxiter=120L,tol=1e-10)
  path <- reticulate::py_to_r(fit$fit_history[["params"]])[-c(1L,2L)]
  residuals <- vapply(path,function(beta) {
    probability <- as.vector(plogis(model%*%beta))
    max(abs(as.numeric(high)-probability))
  },0)
  separation <- which(residuals<=1e-8)[1L]
  probability <- array_from_file(expit(np$dot(matrix,fit$params)))
  upper <- high*(1-probability)
  lower <- (!high)*probability
  total <- min(sum(upper),sum(lower))
  upper <- upper/sum(upper)
  lower <- lower/sum(lower)
  smd <- max(abs(crossprod(upper-lower,z)))
  size <- min(1/sum(upper^2),1/sum(lower^2))
  biggest <- max(upper,lower)
  reason <- if (!is.na(separation)) "separation" else if (!reticulate::py_to_r(fit$converged)) "iteration" else
    if (total<1e-7) "overlap" else if (!is.finite(smd) || smd>=1e-5) "imbalance" else
    if (size<20 || biggest>.15) "concentration" else "passed"
  stats <- data.table(rank,iterations=length(path),first_separation=separation,
                       min_total=total,max_smd=smd,min_ess=size,max_mass=biggest,reason)
  list(stats=stats,trace=data.table(iteration=seq_along(path),maximum_residual=residuals))
}

# 29no09b.2  Compare rejection mechanisms without replacing any fit ----
# Separation can precede the final iteration. If the historical
# warning occurred earlier, use only that diagnosis. The final
# coefficients describe what happens on continuing the solver.
records <- history <- list()
for (group in unique(failures$population)) {
  basic <- baseline_features(group,measurement_group(group))
  for (x in attempts) {
    if (x$tag$population!=group || !is.null(x$weights)) next
    id <- x$tag[,..key]
    y <- panels[[group]]$levels[[id$scale]]
    features <- quarter_design(basic,y,id$rule,3L-id$P94)
    fit <- solver_trace(features[x$positions,,drop=FALSE],x$case)
    native <- failures[id,on=key,why]
    stopifnot(length(native)==1L)
    records[[length(records)+1L]] <- cbind(id,native=native,fit$stats)
    history[[length(history)+1L]] <- cbind(id,fit$trace)
  }
}
result <- rbindlist(records)
print(result[,.(matches=.N),by=reason])
print(result[scale=="rank",.(P12,P94,rule,native,reason,max_smd,min_ess)])
write_precise(result,file.path(out,"rejection_diagnostics.tsv"))
write_precise(rbindlist(history),file.path(out,"rejection_history.tsv.gz"))
cat("Saved",nrow(result),"rejection diagnoses in",out,"\n")
