# 47_progression/early_sets.R
# Each logical column is a separate eligibility decision. The labels
# P12_both and P12_both_pool add the M-H+ directions. In contrast,
# not_selected excludes either sign combination with two P12 calls.
early_sets <- function(g) with(g,data.frame(
  P12_both=early_class,
  P12_both_pool=secondary_class,
  P12_sign=early_raw=="M-H+",
  other_signs=early_raw!="M-H+",
  not_selected=!P12_both,
  all=!is.na(id),
  nonoverlap=early_class & !overlapping_gene,
  P12_common_large=P12_mc_common< -.5 & P12_hmc_common>.5))

properties <- c("P12_mc_common","P12_hmc_common","adult_mc_common","adult_hmc_common","adult_total_common",
  "P12_mc_delta","P12_hmc_delta","adult_mc_delta","adult_hmc_delta","log_length","density",
  "P12_mc_mean","P12_hmc_mean","development_mc","development_hmc","adult_ac","adult_atac",
  "adult_me3","adult_ub","adult_ring","P12_ac","P12_ub","P12_me3","P12_RNA","adult_RNA",
  "normal","gc_specificity","d4","d8","d14","wt_brd","ac_timing")
