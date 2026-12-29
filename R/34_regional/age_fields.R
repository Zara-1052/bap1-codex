# 34_regional/age_fields.R
# The early map is P13. The early DNA and histone assays are P12.
source("34_regional/axis_models.R")
early_pc <- "P13_change"
early_marks <- paste0("P12_",c("ac","me3","ub"),"_response")
early_state <- c("log_nref","log_islands_bp","log_genes_bp","log_ntss","P13_meanpc",
                 "P12_ac_meanrank","P12_me3_meanrank","P12_ub_meanrank")
current_fields <- c(adjust_fields, ub_change, k36_change, early_marks)
early_dna <- c("P12_fraction_response","P12_total_response","P12_fraction_pooled","P12_total_pooled")
age_targets <- adult_dna[c("total","fraction","mc","hmc")]
