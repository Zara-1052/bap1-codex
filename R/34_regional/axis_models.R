# 34_regional/axis_models.R
# Predictor definitions shared by the DNA, RNA and trans comparisons.
source("34_regional/axis_grid.R")
source("34_regional/chromosome_models.R")
source("shared/precision.R")
contact_ages <- c("P13", "adult")
hic_libraries <- paste0(rep(c("ctrl_M", "mut_M"), each = 3L), 1:3)
ub_change <- "adult_ub_response"
pc_change <- "adult_change"
k36_change <- "adult_k36me2_response"
other_marks <- c("ac","atac","me3","ring","k36me3")
sequence_fields <- c("log_nref","fraction_covered","log_genes_bp","log_islands_bp",
                     "log_ntss","log_atac_bp","log_ac_bp","log_ub_bp")
# 'Baseline' in these models includes chromatin levels averaged over
# genotypes. It does not represent a pretreatment measurement.
pooled_fields <- c(sequence_fields, "P13_meanpc", "adult_meanpc",
                   paste0("P12_", c("ac","me3","ub"), "_meanrank"),
                   paste0("adult_", c(other_marks,"ub","k36me2"), "_meanrank"))
adjust_fields <- c(pooled_fields, paste0("adult_", other_marks, "_response"))
adult_dna <- setNames(paste0("adult_", dna_marks, "_response"), dna_marks)

# Report each model gain in the order shown. The contrast is Q² of
# the second model minus Q² of the first on identical held-out rows.
model_pairs <- function(first, second) {
    stopifnot(length(first) == length(second))
    data.table(model1 = first, model2 = second)
}
# All eligible bins have a PC1 observation and at least ten common CpGs.
# Check every key before connecting a group contrast to individual samples.
regional_libraries <- function(d, folder = "34_regional/tables") {
    raw <- readRDS(file.path(folder, "multi25.rds"))[clean == TRUE & ncg >= 10L]
    keys <- c("chrom","start","end")
    stopifnot(!anyDuplicated(d, by = keys), nrow(raw) == nrow(d))
    for (field in keys) stopifnot(identical(raw[[field]], d[[field]]))
    raw
}
