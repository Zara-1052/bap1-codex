# 19_long_genes/matching.R
# Balance two gene sets on measured covariates, then score new assays.
# See section_19f_matched_responses.R for the first explicit comparison.
source("19_long_genes/assays.R")
source("shared/formats.R")
expression_terms <- c("log_length","density","normal_ex","P14_ex","P7_ex","adult_GC_defined_specificity")
state_terms <- c("P7_diff2_vs_GCP_logFC","P14_defined_vs_diff2_logFC","adult_vs_P14_defined_logFC")
normal_terms <- c("d8_enh","d14_enh","d14_gene","d4_signal","d8_signal","d14_signal","wt_brd_signal","enh_touch")
external_terms <- c(expression_terms,normal_terms)
feature_sets <- list(composition = expression_terms,external = external_terms,
                     external_states = c(external_terms,state_terms))

# Positive weights refer to the first set and negative weights to the second.
# Normalize separately, including after removing genes missing in an assay.
rescale_weights <- function(w) {
  stopifnot(any(w > 0),any(w < 0))
  pmax(w,0)/sum(w[w > 0])+pmin(w,0)/(-sum(w[w < 0]))
}
equal_weights <- function(left,right) {
  stopifnot(!any(left & right),any(left),any(right))
  left/sum(left)-right/sum(right)
}
weight_support <- function(w) {
  data.frame(n1 = sum(w > 0),n0 = sum(w < 0),ess1 = 1/sum(w[w > 0]^2),ess0 = 1/sum(w[w < 0]^2),
             largest1 = max(w),largest0 = -min(w))
}

# Minimize the sum of the two relative entropies subject to identical means.
# The dual has opposite signed covariates in the two sets. Its derivative
# is the difference of their standardized weighted means. A zero derivative
# gives the common target without designating either population as fixed.
# R defines the objective and analytical gradient. Keep the same generic
# BFGS solver and numerical primitives to preserve line-search decisions.
entropy_weights <- function(covariates,left,right) {
  np <- reticulate::import("numpy",convert = FALSE)
  special <- reticulate::import("scipy.special",convert = FALSE)
  solver <- reticulate::import("scipy.optimize",convert = FALSE)
  x <- as.matrix(covariates)
  storage.mode(x) <- "double"
  union <- left | right
  stopifnot(!any(left & right),any(left),any(right),all(is.finite(x[union, ])))
  mean_columns <- function(x) {
    total <- reticulate::py_to_r(np$sum(np$ascontiguousarray(x),axis = 0L))
    as.numeric(total)/nrow(x)
  }
  centered <- sweep(x,2,mean_columns(x[union, ,drop = FALSE]),"-")
  spread <- sqrt(mean_columns(centered[union, ,drop = FALSE]^2))
  stopifnot(all(is.finite(spread)),all(spread > 0))
  standardized <- sweep(centered,2,spread,"/")
  a <- np$ascontiguousarray(standardized[left, ,drop = FALSE])
  b <- np$ascontiguousarray(-standardized[right, ,drop = FALSE])
  # The normalized exponentials are exp(score - max(score)) divided by
  # their sum. The gradient is the signed weighted mean of each column.
  objective <- function(beta) {
    first <- np$matmul(a,beta)
    second <- np$matmul(b,beta)
    value <- np$add(special$logsumexp(first),special$logsumexp(second))
    gradient <- np$add(np$matmul(special$softmax(first),a),np$matmul(special$softmax(second),b))
    reticulate::tuple(value,gradient)
  }
  fit <- solver$minimize(objective,np$zeros(ncol(x)),method = "BFGS",jac = TRUE,
                         options = reticulate::dict(maxiter = 2000L,gtol = 1e-8))
  derivative <- as.numeric(reticulate::py_to_r(fit$jac))
  if (max(abs(derivative)) > 1e-6) stop("Insufficient overlap in ",names(covariates)[which.max(abs(derivative))])
  weights <- numeric(nrow(x))
  weights[left] <- as.numeric(reticulate::py_to_r(special$softmax(np$matmul(a,fit$x))))
  weights[right] <- -as.numeric(reticulate::py_to_r(special$softmax(np$matmul(b,fit$x))))
  # Check the normalized exponential formula and balance independently in R.
  beta <- as.numeric(reticulate::py_to_r(fit$x))
  score <- drop(standardized %*% beta)
  normalized <- function(x) {
    adjusted <- exp(x-max(x))
    adjusted/sum(adjusted)
  }
  check <- crossprod(weights[union],standardized[union, ,drop = FALSE])
  stopifnot(max(abs(normalized(score[left])-weights[left])) < 1e-12,
            max(abs(normalized(-score[right])+weights[right])) < 1e-12,
            abs(sum(weights[left])-1) < 1e-12,abs(sum(weights[right])+1) < 1e-12,
            max(abs(check)) < 1e-6)
  attr(weights,"maximum_imbalance") <- max(abs(check))
  weights
}

# Hold learned weights fixed when omitting a chromosome, except for
# restoring each arm to unit mass. The chromosome interval is undefined
# when one chromosome carries all the positive or all the negative mass.
chromosome_interval <- function(w,change,chrom) {
  keep <- w != 0
  x <- change[keep]
  weights <- w[keep]
  group <- chrom[keep]
  stopifnot(all(is.finite(x)))
  estimate <- sum(weights*x)
  mass <- rowsum(cbind(left = pmax(weights,0),right = -pmin(weights,0)),group)
  result <- data.frame(summary = estimate,n_chr = nrow(mass),min_drop = NA_real_,max_drop = NA_real_,
                       chr_lo = NA_real_,chr_hi = NA_real_)
  if (max(mass) >= 1-1e-8) return(result)
  sums <- rowsum(cbind(left = pmax(weights,0)*x,right = -pmin(weights,0)*x),group)
  omitted <- sweep(-sums,2,colSums(sums),"+")/(1-mass)
  jack <- omitted[,1]-omitted[,2]
  n <- length(jack)
  half <- qt(.975,n-1)*sqrt((n-1)/n*sum((jack-mean(jack))^2))
  data.frame(summary = estimate,n_chr = n,min_drop = min(jack),max_drop = max(jack),
             chr_lo = estimate-half,chr_hi = estimate+half)
}
weighted_score <- function(a,w) {
  use <- w != 0
  stopifnot(all(a$valid[use]))
  drop(crossprod(w[use],a$x[use, ,drop = FALSE]))
}

# Score one design against each assay. Estimates conditional on biological
# samples and on genomic positions are kept separate. Where an assay has a
# missing gene, restrict to measured genes and renormalize within arm.
score_design <- function(data,assays,label,weights,allowed = NULL) {
  effects <- individual <- available <- list()
  for (key in names(assays)) {
    a <- assays[[key]]
    if (length(allowed) && !a$name %in% allowed) next
    good <- a$valid & weights != 0
    if (!any(weights[good] > 0) || !any(weights[good] < 0)) next
    w <- rescale_weights(weights*good)
    left <- weighted_score(a,pmax(w,0))
    right <- weighted_score(a,-pmin(w,0))
    difference <- weighted_score(a,w)
    stopifnot(max(abs(left-right-difference)) < 1e-9)
    fit <- estimate_score(a,difference)
    x <- estimate_score(a,left)
    y <- estimate_score(a,right)
    spread <- chromosome_interval(w,a$change,data$chrom)
    stopifnot(abs(spread$summary-fit$estimate) < 1e-8,abs(x$estimate-y$estimate-fit$estimate) < 1e-8)
    header <- data.frame(design = label,metric = a$name,age = a$age,stage = a$stage,units = a$units)
    effects[[key]] <- data.frame(header,fit,weight_support(w),spread,left = x$estimate,left_lo = x$lo,left_hi = x$hi,
      right = y$estimate,right_lo = y$lo,right_hi = y$hi)
    individual[[key]] <- data.frame(header,sample = a$labels,genotype = as.integer(a$mutant),
      group1 = unname(left),group0 = unname(right),contrast = unname(left-right),row.names = NULL)
    available[[a$name]][[a$age]] <- list(assay = a,fit = fit,weight = w)
  }
  # For an age interaction require the identical genes and weights in
  # both assays. Independent age-specific variances add.
  for (name in names(available)) {
    info <- available[[name]]
    if (length(info) != 2L) next
    early <- info$early$assay
    adult <- info$adult$assay
    w <- info$adult$weight
    young <- info$early$fit
    old <- info$adult$fit
    if (any(abs(info$early$weight-w) > 1e-8+1e-5*abs(w))) {
      common <- early$valid & adult$valid & weights != 0
      if (!any(weights[common] > 0) || !any(weights[common] < 0)) next
      w <- rescale_weights(weights*common)
      young <- estimate_score(early,weighted_score(early,w))
      old <- estimate_score(adult,weighted_score(adult,w))
    }
    interaction <- difference_across_ages(young,old)
    spread <- chromosome_interval(w,adult$change-early$change,data$chrom)
    stopifnot(abs(spread$summary-interaction$estimate) < 1e-8)
    effects[[paste0("interaction_",name)]] <- data.frame(design = label,metric = name,age = "interaction",
       stage = paste(adult$stage,early$stage,sep = "_minus_"),units = adult$units,interaction,weight_support(w),spread)
  }
  list(contrasts = dplyr::bind_rows(effects),libraries = dplyr::bind_rows(individual))
}
