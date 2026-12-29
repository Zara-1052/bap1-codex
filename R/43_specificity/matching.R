# 43_specificity/matching.R
# Compare an ATAC direction with a specified reference set. The fit uses
# a separate intercept and the binomial solver written out in chapter 21.
source("21_variant/arm_balance.R")
source("shared/measurements.R")

# Membership is defined before any matching. A comparison with 'other'
# includes all remaining nonsignificant peaks regardless of estimated size.
comparison_sites <- function(sites, case, reference) {
  target <- sites$direction == case
  comparison <- switch(reference,
    small = sites$direction == "other" & abs(sites$Fold) <= .1,
    other = sites$direction == "other",
    gain = sites$direction == "gain")
  stopifnot(!any(target & comparison), any(target), any(comparison))
  which(target | comparison)
}

# Linear and nonlinear terms, built only on the candidate population.
# Scale each column by its population SD after dropping constants.
matching_design <- function(sites, fields, indicators) {
  terms <- list()
  for (key in fields) {
    v <- as.numeric(sites[[key]])
    if (length(v) != nrow(sites) || any(!is.finite(v))) stop("Check ",key)
    if (sqrt(mean((v-mean(v))^2)) < 1e-9) next
    terms[[key]] <- v
    if (startsWith(key,"kmer_") || length(unique(v)) <= 2L) next
    if (key != "Conc_ctrl" && !startsWith(key,"coverage_"))
      terms[[paste0(key,"^2")]] <- v^2
    if (key %in% indicators || startsWith(key,"control")) {
      for (q in c(25,50,75))
        terms[[paste0(key,"_q",q)]] <- as.numeric(v <= quantile(v,q/100,names=FALSE))
    }
  }
  ac <- "adult_core_ac_control"
  ub <- "adult_core_ub_control"
  atac <- "adult_core_atac_control"
  products <- list(c("gc_core","cpg_core"), c("gc_flank","cpg_flank"), c("cpg_core",atac),
                   c("gc_core",atac), c(ac,atac), c(ub,atac), c(ac,ub))
  for (pair in products) {
    if (!all(pair %in% fields)) next
    product <- sites[[pair[1]]] * sites[[pair[2]]]
    # In the source, products between two float32 input columns were
    # rounded before inclusion. Squares above used converted doubles.
    if (all(startsWith(pair,"adult_"))) product <- float32(product)
    terms[[paste(pair,collapse="*")]] <- product
  }
  selected <- vapply(terms,sd,numeric(1)) > 1e-9
  x <- do.call(cbind,terms[selected])
  center <- colMeans(x)
  centered <- sweep(x,2,center)
  scale <- sqrt(colMeans(centered^2))
  list(x = sweep(centered,2,scale,"/"),center= center,scale = scale)
}

# The case gets 1-p and the reference p. Normalize within each side to
# give two weighted means. The signed vector is case minus reference.
match_groups <- function(sites, case, fields, indicators) {
  y <- sites$direction == case
  design <- matching_design(sites,fields,indicators)
  fit <- orientation_fit(design$x,y,alpha = .005,tol = 1e-9,maxit = 80L)
  stopifnot(fit$converged,fit$iterations < 80L)
  p <- fit$probability
  w <- ifelse(y,1-p,p)
  case_weight <- w * y / sum(w[y])
  ref_weight <- w * (!y) / sum(w[!y])
  signed <- case_weight - ref_weight
  stopifnot(min(w) >= 0, all(is.finite(signed)), abs(sum(signed)) < 1e-12)
  before <- colMeans(design$x[y, ]) - colMeans(design$x[!y, ])
  after <- as.vector(crossprod(signed,design$x))
  balance <- data.frame(feature=colnames(design$x),before,after,row.names=NULL)
  worst <- which.max(abs(after))
  if (abs(after[worst]) >= .005) {print(balance[worst, ]); stop("Insufficient balance")}
  support <- data.frame(n_case=sum(y),ess_case=1/sum(case_weight^2),max_case=max(case_weight),
      n_reference=sum(!y),ess_reference=1/sum(ref_weight^2),max_reference=max(ref_weight),
      max_imbalance=abs(after[worst]),p10_overlap=unname(quantile(w,.1)),
      mean_case_overlap=mean(w[y]),n_covariates=ncol(design$x))
  model <- data.frame(feature=names(design$center),center=design$center,scale=design$scale,
                      coefficient=head(fit$coefficients,-1L), intercept=tail(fit$coefficients,1L),
                      iterations=fit$iterations,row.names=NULL)
  list(signed = signed, support=support, balance=balance, model=model)
}
