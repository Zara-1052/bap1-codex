# 44_valleys/conditional_terms.R
# Control-derived DNA terms and extra hypotheses for the RING1B comparison.
source("shared/overlap_fit.R")

# The four cortical shifts are only observed for loci that pass the
# additional depth screen. A published interval overlap needs no such restriction.
cortical_shifts <- c("Li_delta","Gu_dN","Gu_a1","Gu_a2")
valley_outcomes <- c("core_total_normal","core_total_mut_age","core_total_P12_ctrl","core_total_adult_ctrl",
  "core_total_P12","core_total_adult","core_total_interaction","core_mc_adult","core_hmc_adult",
  "flank_total_adult","spatial_total_adult","near_adult_ac_d","near_adult_ub_d","near_adult_atac_d",
  "near_adult_me3_d","near_adult_ring_d","q30_near_earlier_batch_d","Gu_dN","Gu_a1","Gu_a2",
  "Li_delta","P39_cKO_hypo_401")

# Match the shape of the normal trajectory without selecting on the
# control pools used to evaluate it. Include a square and a square root
# of each central total for curvature near low modification.
conditional_design <- function(x,early,late) {
  np <- reticulate::import("numpy",convert=FALSE)
  logarithm <- function(y) array_from_file(np$log1p(np$array(as.numeric(y))))
  terms <- list()
  for (region in c("core","flank")) for (mark in c("total","hmc")) for (age in c("adult","P12")) {
    group <- if (age=="adult") late else early
    value <- x[[paste(region,age,mark,paste0("B",group),"c",sep="_")]]
    name <- paste(age,mark,region,sep="_")
    terms[[name]] <- value
    if (region=="core" && mark=="total") {
      average <- as.numeric(reticulate::py_to_r(np$mean(np$array(value))))
      terms[[paste0(name,"_sq")]] <- (value-average)^2
      terms[[paste0(name,"_sqrt")]] <- sqrt(pmin(100,pmax(0,value)))
    }
  }
  dna <- names(terms)
  position <- list(cpg=logarithm(x$cpg),gc=x$gc,tss=logarithm(x$tss_dist),
      island=logarithm(x$distance_island),visible=x$visible_500,earlier_c=x$q30_near_earlier_batch_c)
  baseline <- c(dna,names(position))
  initial <- c("near_P12_ac_c","near_P12_me3_c","near_P12_ub_c","near_adult_ac_c","near_adult_me3_c",
               "near_adult_atac_c","near_adult_k36me2_c","P20","P10")
  ub <- c("near_adult_ub_c","near_adult_ub_d")
  post <- c("near_adult_ac_d","near_adult_me3_d","near_adult_atac_d","near_adult_k36me2_d")
  public <- c("Li_wt","Li_delta","Gu_wt","Gu_a1","Gu_dN")
  models <- list(observed=character(),DNA=dna,DNA_location=baseline,DNA_state=c(baseline,initial),
       DNA_Ub=c(baseline,initial,ub),all_changes=c(baseline,initial,ub,post),
       cortical=public,cortical_DNA=c(public,dna))
  values <- cbind(as.data.frame(terms),as.data.frame(position),x[c(initial,ub,post,public)])
  list(X=values,models=models)
}

# Fit a specified population, checking observed outcomes after selecting
# predictors. Return split-level diagnostics, balance, both signed means,
# summit weights for the primary threshold and eligible chromosome refits.
conditional_contrast <- function(x,measured,site_index,subset,cutoff,early,late) {
  np <- reticulate::import("numpy",convert=FALSE)
  design <- conditional_design(x,early,late)
  models <- if (subset=="early_only") names(design$models) else c("observed","DNA","DNA_Ub","all_changes")
  support <- estimates <- check <- weights <- omitted <- list()
  for (model in models) {
    covariates <- design$X[design$models[[model]]]
    use <- if (ncol(covariates)) complete.cases(covariates) else rep(TRUE,nrow(x))
    external <- startsWith(model,"cortical")
    if (external) stopifnot(all(use==(x$joint_N>0)))
    fields <- if (external) valley_outcomes else setdiff(valley_outcomes,cortical_shifts)
    outcomes <- data.matrix(measured[use,fields])
    stopifnot(all(is.finite(outcomes)))
    predictors <- covariates[use,,drop=FALSE]
    case <- x$ring_direction[use]=="gain"
    fit <- fit_overlap(predictors,case)
    a <- fit$a
    b <- fit$b
    tag <- data.frame(panel="ring",cut=cutoff,subset,model,early,late,n1=sum(case),n0=sum(!case))
    support[[model]] <- data.frame(tag,ess1=1/sum(a^2),ess0=1/sum(b^2),
                                   max1=max(a),max0=max(b),fit$diagnostics)
    if (cutoff==30)
      weights[[model]] <- data.frame(tag,x_index=site_index[use]-1L,gain_weight=a,below_weight=b)
    if (ncol(predictors)) {
      m <- as.matrix(predictors)
      check[[model]] <- data.frame(tag,col=names(predictors),
                        mean1=as.vector(crossprod(a,m)),mean0=as.vector(crossprod(b,m)))
    }
    estimates[[model]] <- data.frame(tag,measure=fields,high=as.vector(crossprod(a,outcomes)),
        low=as.vector(crossprod(b,outcomes)),difference=as.vector(crossprod(a-b,outcomes)))

    # Hold segmentation fixed under each omission. Refit all site weights,
    # including standardization. These are genomic influence intervals.
    if (subset=="early_only" && cutoff==30) for (chr in paste0("chr",1:19)) {
      keep <- x$chrom[use]!=chr
      leave <- fit_overlap(predictors[keep,,drop=FALSE],case[keep])
      diff <- array_from_file(np$matmul(np$array(leave$a-leave$b),
                                        np$ascontiguousarray(outcomes[keep,,drop=FALSE])))
      omitted[[length(omitted)+1L]] <- data.frame(tag,chrom=chr,ess1=1/sum(leave$a^2),
        ess0=1/sum(leave$b^2),status=leave$diagnostics$status,as.list(setNames(diff,fields)))
    }
  }
  lapply(list(observations=estimates,support=support,balance=check,weights=weights,
              omissions=omitted),dplyr::bind_rows)
}
