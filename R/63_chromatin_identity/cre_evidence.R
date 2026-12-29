# 63_chromatin_identity/cre_evidence.R
# Atoh1 and insertion-site signal is weighted by accessibility and binding.
# A mark must separate the two reference groups before it can classify a
# library. Use the same batch when both groups remain after leaving it out.
cre_by_group <- function(d,excluded,same_batch=TRUE) {
  control <- d$label %in% c("ctrl","wt_dev")
  mutant <- d$label=="mut"
  keep <- !d$library %in% excluded
  result <- data.frame(row.names=seq_len(nrow(d)))
  for (marker in c("atoh1","ins")) {
    width <- if (marker=="atoh1") 10000 else 175000
    background <- if (marker=="atoh1") 2e6 else 4e6
    ratio <- (d[[paste0(marker,"_in")]]/width)/(d[[paste0(marker,"_bg")]]/background)
    ctrl <- mut <- rep(NA_real_,nrow(d))
    scope <- rep("group",nrow(d))
    for (i in seq_len(nrow(d))) {
      peers <- keep & d$group==d$group[i] & d$library!=d$library[i]
      batch <- peers & d$batch==d$batch[i]
      if (same_batch && any(batch & control) && any(batch & mutant)) {
        scope[i] <- "batch"
        peers <- batch
      }
      ctrl[i] <- median(ratio[peers & control],na.rm=TRUE)
      mut[i] <- median(ratio[peers & mutant],na.rm=TRUE)
    }
    informative <- abs(log(mut)-log(ctrl))>=log(1.5)
    usable <- is.finite(ratio) & ratio>0 & !is.na(ctrl) & !is.na(mut)
    closer <- abs(log(ratio)-log(mut))<abs(log(ratio)-log(ctrl))
    call <- ifelse(!usable,NA_character_,ifelse(!informative,"marker_not_informative",
                    ifelse(closer,"cre_like","cre_neg_like")))
    result[[paste0(marker,"_scope")]] <- scope
    result[[paste0(marker,"_ratio")]] <- ratio
    result[[paste0(marker,"_call")]] <- call
    result[[paste0(marker,"_ctrl_median")]] <- ctrl
    result[[paste0(marker,"_mut_median")]] <- mut
  }
  result
}

# A threshold flag requires disagreement on both flank definitions.
threshold_flag <- function(d) {
  both_low <- d$stateA %in% c("deleted","partial") & d$stateB %in% c("deleted","partial")
  both_high <- d$stateA %in% c("intact","partial") & d$stateB %in% c("intact","partial")
  dplyr::case_when(
    d$label %in% c("ctrl","wt_dev") & both_low ~ "control_not_intact",
    d$label=="mut" & both_high ~ "mutant_not_deleted",
    d$stateA=="unresolved" & d$stateB=="unresolved" ~ "too_sparse",
    d$stateA=="no_reference" | d$stateB=="no_reference" ~ "no_same_mark_control",
    d$stateA=="unresolved" | d$stateB=="unresolved" ~ "partly_resolved",
    TRUE ~ NA_character_)
}

# Reconstruct the historical rule. This assumes a control should be
# Cre-negative. Section 63i2 restores the recorded Ctrl3 genotype.
historical_verdict <- function(d) {
  core_flag <- d$flag %in% c("control_not_intact","mutant_not_deleted") |
    (d$label=="ctrl" & d$class2 %in% c("mutant_level","between","below_mutants")) |
    (d$label=="mut" & d$class2 %in% c("control_level","between","above_controls"))
  # RING1B binds the Atoh1 region. Its count-based marker is chr8.
  cre <- ifelse(d$group=="RING1B|adult|counts",d$ins_call,d$atoh1_call)
  cre_flag <- (d$label=="ctrl" & cre %in% "cre_like") | (d$label=="mut" & cre %in% "cre_neg_like")
  consistent <- (d$label=="ctrl" & (d$class2=="control_level" |
                    (d$stateA=="intact" & d$stateB=="intact"))) |
                (d$label=="mut" & (d$class2=="mutant_level" |
                    (d$stateA=="deleted" & d$stateB=="deleted")))
  dplyr::case_when(
    d$label=="wt_dev" & d$class2=="mutant_level" ~ "check",
    d$label=="wt_dev" ~ "reference_wt",
    core_flag & cre_flag ~ "MISMATCH_corroborated",
    core_flag ~ "bap1_disagrees_cre_agrees_or_uninformative",
    cre_flag & consistent ~ "cre_marker_opposite_label_bap1_consistent",
    cre_flag ~ "cre_marker_opposite_label_bap1_unresolved",
    consistent ~ "consistent",
    d$stateA=="no_reference" | d$stateB=="no_reference" ~ "no_same_mark_control",
    TRUE ~ "unresolved_sparse")
}

# Compare each library to the remaining members of its group.
# Keeping core and Cre exclusions separate lets a recorded Cre-positive
# control contribute to the intact Bap1 reference without diluting the
# Cre-negative marker reference.
screen_libraries <- function(d,excluded,cre_excluded=excluded,same_batch=TRUE) {
  core <- retention_by_library(d,excluded)
  markers <- cre_by_group(d,cre_excluded,same_batch)
  screened <- cbind(d,core,markers)
  screened$flag <- threshold_flag(screened)
  screened$verdict <- historical_verdict(screened)
  screened
}
sensitivity_counts <- function(d,excluded) {
  od <- retention_by_library(d,excluded,phi=2)
  raw <- retention_by_library(d,excluded,raw=TRUE)
  adjusted <- data.frame(class2_phi2=od$class2,retB_phi2_lo=od$retB_lo,retB_phi2_hi=od$retB_hi,
                         vsMB_phi2_lo=od$vsMB_lo,vsMB_phi2_hi=od$vsMB_hi)
  keep <- grep("^(ret[AB]|state[AB])",names(raw),value=TRUE)
  cbind(adjusted,setNames(raw[keep],paste0("rawcount_",keep)))
}
