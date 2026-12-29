# 46_ring_dna/balance_terms.R
# Estimate differences between groups on the same measured background.
source("shared/overlap_fit.R")
comparisons <- c("activity","inactive","active","all_ring","inactive_loss","ac_loss","absence","activation_only")
balance_models <- c("unweighted","DNA","ub","initial","initial_DNA","activity","joint")
# Return original site indices and a logical indicator of the first arm.
matching_population <- function(x,panel,question) {
  ub <- x$panel==panel & x$ub_direction=="gain"
  both <- ub & x$ring_direction=="gain"
  tested <- ub & x$ring_direction %in% c("gain","other")
  take <- switch(question,activity=both,activation_only=ub & x$ring_direction=="other",
      inactive=tested & !x$ctrl_ac,active=tested & x$ctrl_ac,all_ring=tested,
      inactive_loss=ub & !x$ctrl_ac & x$ring_direction %in% c("other","loss"),
      ac_loss=tested & x$ac_direction=="loss",absence=tested & x$ac_direction=="none")
  case <- if (question %in% c("activity","activation_only")) x$ctrl_ac else if (question=="inactive_loss")
    x$ring_direction=="loss" else both
  keep <- which(take)
  stopifnot(min(sum(case[keep]),sum(!case[keep]))>=15)
  list(index=keep,case=case[keep])
}
balance_variables <- function(x,question,split) {
  values <- list()
  for (zone in c("core","flank")) for (age in c("P12","adult")) for (mark in c("total","hmc")) {
    name <- paste(zone,age,mark,sep="_")
    values[[name]] <- x[[paste0(name,"_B",split,"_c")]]
  }
  # Hinge terms let the fitted association change along the baseline scale.
  for (age in c("P12","adult")) for (k in c(5,20,50,80))
    values[[paste0(age,"_T_above",k)]] <- pmax(0,values[[paste0("core_",age,"_total")]]-k)
  dna <- names(values)
  ub <- c("ub_Fold","ub_Conc_ctrl","near_adult_ub_d","near_adult_ub_c")
  structure <- c("distance","CG","gc","visible_500","cgi","width","q30_near_earlier_batch_c")
  # Match the log1p and mean primitives used by the optimizer. Tiny
  # last-place changes can alter a trust-region stopping decision.
  np <- reticulate::import("numpy",convert=FALSE)
  log_one_plus <- function(z) array_from_file(np$log1p(np$array(as.numeric(z))))
  values$distance <- log_one_plus(x$tss_dist)
  values$CG <- log_one_plus(x$cpg)
  values$width <- log_one_plus(x$ub_width)
  initial <- c("near_P12_ac_c","near_P12_me3_c","near_P12_ub_c","near_adult_me3_c","near_adult_k36me2_c")
  active <- if (!question %in% c("activity","activation_only")) c("near_adult_ac_c","near_adult_atac_c")
  if (question=="all_ring") active <- c(active,"ctrl_ac")
  response <- c("near_adult_me3_d","near_adult_k36me2_d","near_adult_ac_d","near_adult_atac_d")
  for (name in c(ub,structure,initial,active,response))
    if (!name %in% names(values)) values[[name]] <- as.numeric(x[[name]])
  # The starting H2AK119ub level and response both enter this comparison.
  squares <- c("near_adult_ub_d","ub_Fold","CG","q30_near_earlier_batch_c")
  for (name in squares) {
    average <- as.numeric(reticulate::py_to_r(np$mean(np$array(values[[name]]))))
    values[[paste0(name,"_sq")]] <- (values[[name]]-average)^2
  }
  base <- c(ub,structure,paste0(squares,"_sq"))
  state <- c(ub,structure,initial,active,paste0(squares,"_sq"))
  sets <- list(unweighted=character(),DNA=dna,ub=base,initial=state,initial_DNA=c(state,dna),
        activity=c(state,dna,tail(response,2)),joint=c(state,dna,response))
  list(values=as.data.frame(values),sets=sets)
}
# Evaluation DNA always comes from the complementary half. Chromatin
# comparisons use the available tracks and have no paired split assignment.
held_features <- function(x,hold) {
  out <- list()
  for (zone in c("core","flank","near")) for (age in c("adult","P12")) for (mark in c("total","mc","hmc")) {
    name <- paste(zone,age,mark,sep="_")
    for (suffix in c("c","d"))
      out[[paste(name,suffix,sep="_")]] <- x[[paste0(name,"_B",hold,"_",suffix)]]
  }
  for (mark in c("total","mc","hmc")) {
    adult <- out[[paste0("core_adult_",mark,"_d")]]
    out[[paste0("core_interaction_",mark)]] <- adult-out[[paste0("core_P12_",mark,"_d")]]
    out[[paste0("ctrl_age_",mark)]] <- out[[paste0("core_adult_",mark,"_c")]]-out[[paste0("core_P12_",mark,"_c")]]
    out[[paste0("spatial_",mark)]] <- adult-out[[paste0("flank_adult_",mark,"_d")]]
  }
  fields <- c("near_adult_ac_c","near_adult_me3_c","near_adult_ac_d","near_adult_me3_d","near_adult_atac_d",
          "near_adult_k36me2_d","near_adult_ring_d","q30_near_primary_d","q30_near_earlier_batch_d",
          "unique_near_primary_d","unique_near_earlier_batch_d","near_adult_ub_d","ub_Fold","near_adult_gst_d")
  for (field in fields) out[[field]] <- x[[field]]
  as.matrix(as.data.frame(out))
}
