# Rscript verification/chromatin/check_23.R from research/R
# The matching audit preserved 5 significant digits, 4 significant digits
# for standardized differences, and 4 decimal places for raw paired effects
# and split correlations. The half-step relative bound for 5 significant
# digits is 5e-5. Allow an additional 2e-7 absolute for finite differences
# in gradient-based matching and IRLS. Counts, group IDs and signs of
# fitted contrasts are exact. Solver-specific flags are reported separately.
source("verification/chromatin/compare_tables.R")
out <- "23_active_domains/tables"
ref <- "../reviews/opus_audit/me3_matching/results"
check <- function(name,key,continuous,earlier=FALSE,atol=2e-7,rtol=5e-5,thresholds=list()) {
  dir <- if (earlier) file.path(out,"historical") else out
  file <- paste0(name,".tsv")
  fresh <- fread(file.path(dir,file),na.strings=c("","NA"))
  previous <- fread(file.path(ref,file),na.strings=c("","NA"))
  if (name=="matched_excess") {
    flags <- c("pair","contrast","method","converged","max_std_gap")
    solver <- merge(fresh[,..flags],previous[,..flags],by=key,suffixes=c("_R","_reference"))
    solver[,stop_changed:=converged_R!=converged_reference]
    fwrite(solver,"verification/chromatin/23b_solver.tsv",sep="\t",na="NA")
    print(solver[method=="ebal", .(n=.N, earlier_stop=sum(!converged_reference),R_stop=sum(!converged_R),
                                  changed=sum(stop_changed),max_R=max(max_std_gap_R),max_archive=max(max_std_gap_reference))])
    fresh[,converged:=NULL]
    previous[,converged:=NULL]
  }
  compare_tables(paste0("23_",name),fresh,previous,key,continuous,atol,rtol,thresholds)
}
check("reproduce_cells",c("library","cell"),character(),atol=0,rtol=0)
check("reproduce_pair_effects","pair",setdiff(names(fread(file.path(out,"reproduce_pair_effects.tsv"))),"pair"),
      atol=.00005000001,rtol=0)
check("change_reliability",c("assay","weight"),"r",atol=.00005000001,rtol=0)
check("ubup_by_class",c("pair","cls","overlay"),
      c("me3_effect","ac_ctrl","ac_change","ub_ctrl","ub_change","me3_ctrl_adult_other","me3_ctrl_p12",
        "k4_ctrl","ac_change_aggregate","ub_change_aggregate","ac_ctrl_enrichment_aggregate"),TRUE)
check("matched_excess",c("pair","contrast","method"),
      c("E_treated","E_comp_raw","excess_raw","se_raw_jk","E_comp_adj","excess_adj","se_adj_jk","ess_comp",
        "treated_territory_kept","max_std_gap","E_treated_kept"),TRUE,thresholds=list(excess_raw=0,excess_adj=0))
check("balance",c("pair","contrast","method","covariate"),c("smd_before","smd_after"),TRUE,rtol=5e-4)
check("decomposition",c("pair","comparator","spec"),
      c("excess","E_comp","ess_comp","max_std_gap","ub_change_treated","ub_change_comp",
        "ac_change_treated","ac_change_comp"),TRUE,thresholds=list(excess=0))
check("converse_balance",c("pair","group"),
      c("excess_raw","excess_adj","ess_comp","max_std_gap","ub_change_treated","ub_change_comp_raw",
        "ub_change_comp_adj","ac_change_treated","ac_change_comp_adj","se_adj_jk"),TRUE,thresholds=list(excess_adj=0))
check("glm_coefficients",c("pair","model","term"),
      c("coef_log2_per_sd","se_log2_per_sd","sd","coef_log2_per_unit"),TRUE,thresholds=list(coef_log2_per_unit=0))
check("sensitivity_covariate_sources",c("pair","variant","method","comparator","term"),
      c("excess","ess_comp","ub_change_comp"),TRUE)
check("grid_ub_x_ac",c("pair","ub_q","ac_q"),
      c("frac_ub_up_bp","mean_ub_change","mean_ac_change","me3_effect"))
check("within_strata_contrasts",c("pair","ub_q","ac_q"),
      c("me3_ac_loss_q1","me3_ac_gain_q5","ac_loss_minus_gain","me3_ub_gain_q5",
        "me3_ub_loss_q1","ub_gain_minus_loss"))
check("mirror_ac_change",c("pair","overlay","ac_bin"),c("mean_ub_change","me3_effect"))
check("element_level","pair",c("E_up","E_none","excess"))
