# 45_acquisition/history_variables.R
# Biological comparisons are defined on three fixed supports, each
# requiring its most complete model's measurements before any fitting.
sequence_terms <- c("log_n","log_nref","gc","visible","log_tss","log_cgi","exon_bp","coding_body_bp","repeats_bp")
young_measurements <- c("W7","T7")
older_measurements <- c("W79","T79")
normal_ac <- c("d4","d8","d14","P7","P60")
cell_stages <- c("cre_P04_progenitor","cre_P07_diff","cre_P07_mature","cre_P14_diff","cre_P14_mature","cre_P63_mature")
initial <- c("ac12_c","k27_12_c","ub12_c","k4_12_ref")
controls <- c("k4_c","ac_c","ring_c","atac_c","k27_c","ub_c","k36me2_c","z_c","me1_c")
changes <- c("k4_d","ac_d","ring_d","atac_d","k27_d","ub_d","k36me2_d","z_d","me1_d")
regional_terms <- c("adult_pc","adult_pc_d","P13_pc","P13_pc_d","cov_log","cov_change")
readout <- c("total_P12_ctrl","total_adult_ctrl","hmc_adult_ctrl","total_P12_mut","total_adult_mut","hmc_adult_mut",
 "total_P12","total_adult","total_normal","total_mut_age","total_interaction","hmc_adult","mc_adult",
 "mc_interaction","hmc_interaction","hmc_normal","mc_normal")
base_terms <- c(sequence_terms,young_measurements,older_measurements,normal_ac,initial,controls,changes,
               "ac12_d","k27_12_d","ub12_d")
history_models <- function(study) {
  external <- c(sequence_terms,young_measurements,older_measurements)
  earlier <- c(external,normal_ac,initial)
  baseline <- c(earlier,controls)
  complete <- c(baseline,changes)
  if (study=="atlas") return(list(strata=character(),early=earlier,with_atlas=c(earlier,cell_stages),
                                  all_changes=c(complete,cell_stages)))
  if (study=="region") return(list(strata=character(),control=baseline,all_changes=complete,
                                    plus_region=c(complete,regional_terms)))
  stopifnot(study=="common")
  list(strata=character(),location=sequence_terms,young_adult=c(sequence_terms,young_measurements),
    both_ages=external,normal=c(external,normal_ac),early=earlier,control=baseline,
    H2A=c(baseline,"ub_d","k27_d","ring_d"),active_changes=c(baseline,"k4_d","ac_d","atac_d"),
    all_changes=complete,both_times=c(complete,"ub12_d","ac12_d","k27_12_d"))
}
history_support <- function(x,study) {
  required <- c(base_terms,switch(study,atlas=cell_stages,region=regional_terms,NULL))
  clean <- rowSums(!is.finite(as.matrix(x[required])))==0
  list(required=required,valid=clean & x$external_n>=3L,known=clean)
}
