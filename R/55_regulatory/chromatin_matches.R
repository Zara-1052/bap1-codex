# 55_regulatory/chromatin_matches.R
# Compare mutations at sites sharing the same expected normal trajectory.
# All group labels refer to chromatin, never to the sign of mutant DNA.
source("55_regulatory/normal_profiles.R")
partners <- c("K_in_R","R_in_K")
separate_marks <- c("K_no_R","R_no_K","Ac_all","Ac_alone","ATAC_all")
outcome_names <- unlist(lapply(c("total","hmc","mc"),function(mark)
  paste0(mark,"_",c(stage_names,"P12","adult","normal","mut_age","interaction"))))
effect_calls <- c("adult_down5","adult_up5","interaction_down5","interaction_up5")
endpoints <- c(outcome_names,effect_calls)
prior_dna <- c(young_measurements,older_measurements,normal_ac)
control_signals <- c(initial,controls)
responses <- c("ac12_d","k27_12_d","ub12_d",changes)
balance_checks <- c(screen_levels,pred_levels,sequence_terms,prior_dna,control_signals,responses,
                    "ub_gain","ring_gain","distal",exposures)
calibrated_terms <- c(pred_levels,cross_terms,sequence_terms)

# For a conditional comparison keep the partner fixed and let acetylation
# vary. Only the primary comparison excludes sites with both responses.
chromatin_arms <- function(t,contrast) {
  k <- t$flag_k4
  r <- t$flag_ring
  loss <- t$flag_ac_loss
  open <- t$flag_atac
  define <- function(case,other,omit) {
    stopifnot(!any(case & other))
    list(case=case,other=other,omit=omit)
  }
  switch(contrast,
    KR_vs_Ac=define(k & r & !loss,loss & !(k & r),c("k4","ring","ac")),
    K_in_R=define(k & r,!k & r,"k4"),
    K_no_R=define(k & !r,!k & !r,"k4"),
    R_in_K=define(k & r,k & !r,"ring"),
    R_no_K=define(!k & r,!k & !r,"ring"),
    Ac_all=define(loss,!loss,"ac"),
    Ac_alone=define(loss & !k & !r,!loss & !k & !r,"ac"),
    ATAC_all=define(open,!open,"atac"),stop("Unknown group ",contrast))
}
# Each estimate in a column of the comparison uses the same subset.
# The core analysis does not require He coverage or earlier acetylation.
available_windows <- function(t,mode) {
  fields <- switch(mode,core=setdiff(balance_checks,prior_dna),common=balance_checks,
                   atlas=c(balance_checks,cell_stages),regional=c(balance_checks,regional_terms))
  measured <- rowSums(!is.finite(as.matrix(t[fields])))==0
  if (mode=="core") stopifnot(all(measured))
  has_depth <- mode=="core" | t$external_n>=3
  list(fields=fields,eligible=measured & has_depth,measured=measured,has_depth=has_depth)
}
# The full adjustment must exclude the response used to define an arm.
# Including other changes is descriptive and can condition on consequences.
balancing_models <- function(mode,omit) {
  dna <- calibrated_terms
  normal <- c(dna,prior_dna)
  state <- c(normal,control_signals)
  change <- setdiff(responses,paste0(omit,"_d"))
  active <- intersect(c("atac_d","ac_d","k4_d"),change)
  if (mode=="core") return(list(raw=character(),screen=c(screen_levels,sequence_terms),
                                 calibrated=dna,fine=dna))
  if (mode=="atlas") return(list(covered=character(),calibrated=dna,before=c(normal,initial),
    with_atlas=c(normal,initial,cell_stages),full=c(state,change,cell_stages)))
  if (mode=="regional") return(list(covered=character(),calibrated=dna,
                      full=c(state,change),region=c(state,change,regional_terms)))
  stopifnot(mode=="common")
  list(covered=character(),calibrated=dna,He=c(dna,young_measurements,older_measurements),
       activity=c(dna,normal_ac),normal=normal,prior=c(normal,initial),control=state,
       ub=c(state,"ub_d","ub12_d"),active=c(state,"ub_d","ub12_d",active),full=c(state,change))
}
# Code distinct four-dimensional cells in lexicographic order from zero.
# Negative predictions and the 100% boundary are not clipped.
profile_bins <- function(t,rule="normal") {
  if (rule=="none") return(rep(0L,nrow(t)))
  fields <- if (rule=="screen") screen_levels else pred_levels
  widths <- if (rule=="fine") rep(5,4) else c(10,10,5,5)
  digits <- floor(sweep(as.matrix(t[fields]),2,widths,"/"))
  stopifnot(all(is.finite(digits)))
  index <- 0
  for (j in 1:4) index <- index*(1+diff(range(digits[,j])))+digits[,j]-min(digits[,j])
  match(index,sort(unique(index)))-1L
}
response_matrix <- function(t,fields) {
  z <- t[outcome_names]
  for (effect in c("adult","interaction")) {
    v <- t[[paste0("total_",effect)]]
    z[[paste0(effect,"_down5")]] <- v< -5-1e-6
    z[[paste0(effect,"_up5")]] <- v>5+1e-6
  }
  result <- as.matrix(cbind(z[endpoints],t[fields]))
  storage.mode(result) <- "double"
  stopifnot(all(is.finite(result)))
  result
}

# Fit a single pair of groups in a single population for one assignment.
# Retain the 19 fixed-weight omissions for each estimate, including the
# difference. The paired covariance matters for that last interval.
match_population <- function(t,meta,contrast,mode) {
  arms <- chromatin_arms(t,contrast)
  eligible <- available_windows(t,mode)
  use <- which(eligible$eligible & (arms$case | arms$other))
  x <- t[use, ]
  index <- arms$case[use]
  n <- sum(index)
  z <- response_matrix(x,eligible$fields)
  models <- balancing_models(mode,arms$omit)
  support <- weights <- records <- estimates <- errors <- list()
  for (model in names(models)) {
    tag <- data.frame(meta,mode,contrast,model)
    rule <- switch(model,raw="none",covered="none",fine="fine",screen="screen","normal")
    terms <- models[[model]]
    stopifnot(!any(paste0(arms$omit,"_d") %in% terms))
    group <- profile_bins(x,rule)
    fit <- if (min(n,nrow(x)-n)<10) "too few regions" else
      tryCatch(stratified_overlap(x[terms],index,group),error=function(e) conditionMessage(e))
    if (!is.character(fit)) {
      support[[model]] <- data.frame(tag,all_case=sum(arms$case),all_other=sum(arms$other),
                    incl_case=n,incl_other=nrow(x)-n,rule,fit$diagnostics)
      masses <- rowsum(t(fit$weights),x$chrom)
      if (1-max(masses)<1e-5) fit <- "effective single chromosome"
    }
    if (is.character(fit)) {
      errors[[model]] <- data.frame(tag,message=fit,n_case=n,n_other=nrow(x)-n)
      next
    }
    effects <- weighted_omissions(z,fit$weights,x$chrom)
    names(effects) <- c("other","case","difference")
    for (arm in names(effects)) {
      label <- paste(model,arm)
      records[[label]] <- data.frame(tag,arm,as.list(effects[[arm]][1, ]))
      estimates[[label]] <- effects[[arm]]
    }
    if (contrast=="KR_vs_Ac" && mode %in% c("core","common") &&
        model %in% c("calibrated","normal","full","fine")) {
      mass <- colSums(fit$weights)
      keep <- mass>0
      weights[[model]] <- data.frame(tag,site=x$site[keep],case=index[keep],
                                     weight=mass[keep],cell=group[keep])
    }
  }
  list(support=dplyr::bind_rows(support),records=dplyr::bind_rows(records),
       estimates=unname(estimates),weights=dplyr::bind_rows(weights),errors=dplyr::bind_rows(errors))
}
