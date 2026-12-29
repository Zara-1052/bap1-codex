# 34_regional/mark_context.R
# The same non-CG and gene context terms enter the descriptive and
# predictive comparisons. An eligible context has at least 50 sites
# observed in both group tracks within the stated region.
source("34_regional/joint_marks.R")
source("34_regional/gene_interaction.R")
deep_contexts <- c("CAC","CC","CTC","other_CA","other_CT")
context_dna <- unname(adult_dna[c("total","hmc","mc","fraction")])
context_fields <- c("gc_frac","cac_number","cac_coverage","ca_number","cc_number","ctc_number")
raw_context <- function(folder = "34_regional/tables") readRDS(file.path(folder,"context25.rds"))

# All chromatin levels and changes are ranked on clean bins except
# in the earlier GST comparison. DNA requires ten common CpGs after
# ranking. A masked comparison also requires 12.5 kb remaining signal.
context_partitions <- function() {
    list(pooled = c(ub_change,k36_level),control = c(ub_change,k36_control),
        logs = c("adult_ub_logdiff","adult_k36me2_logmean"),
        masked = c("ub_outside",k36_level),shift = c(ub_change,k36_change),
        half_1 = c("adult_ub_half0",k36_level),half_2 = c("adult_ub_half1",k36_level))
}
