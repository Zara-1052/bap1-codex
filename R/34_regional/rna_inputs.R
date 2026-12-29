# 34_regional/rna_inputs.R
# Join the 25 kb DNA, histone and nuclear RNA measurements on all three
# coordinate fields. Preserve the original column order for tree fits.
source("34_regional/age_fields.R")
source("34_regional/gene_bins.R")
structural <- c(adjust_fields, ub_change, k36_change)
history_fields <- c(structural,early_dna,early_pc,early_marks)
tree_sets <- c("base","base_P","base_RNA","base_RNA_P","base_RNA_P_noU","history_RNA","history_RNA_P")

rna_inputs <- function(folder = "34_regional/tables") {
    dna <- regional_bins(folder)
    rna <- readRDS(file.path(folder,"rna25.rds"))
    outside <- readRDS(file.path(folder,"atac_mask.rds"))
    for (x in list(dna,rna,outside)) {
        stopifnot(!anyDuplicated(x, by = bed_keys), nrow(x) == nrow(dna))
        for (k in bed_keys) {
            bad <- which(is.na(x[[k]]) | x[[k]] != dna[[k]])
            if (length(bad)) {
                print(x[bad[1L], ..bed_keys])
                stop("Unpaired coordinate at ",bad[1L])
            }
        }
    }
    # Include abundance and change, their interactions, detection and
    # a log transform of counts. Keep the untransformed count for gating.
    rna[, cov_delta_activity := cov_change * cov_mean]
    rna[, cov_mean_sq := cov_mean^2]
    rna[, cov_fold_activity := cov_logfold * cov_log]
    rna[, cov_log_sq := cov_log^2]
    rna[, cov_size := rna_log1p(cov_count)]
    rna[, cov_detected := as.integer(cov_count > 0L)]
    features <- setdiff(names(rna),bed_keys)
    off_peak <- c("full_n",paste0("full_",dna_marks),"combined_n","combined_fraction",
                  "combined_total","ub_outside","kept_bp")
    result <- cbind(dna,rna[, ..features],outside[, ..off_peak])
    stopifnot(!anyDuplicated(names(result)))
    result
}
# Each cohort has its own training population. Filtering to fragments
# and restricting DNA sites answer distinct questions. The one masked
# H2AK119ub variant also changes a predictor.
rna_populations <- function(d) {
    empty <- d$cov_count == 0L
    expressed <- d$cov_count >= 500L & d$wb_n >= 1L
    valid <- d$full_n >= 10L & is.finite(d$full_fraction)
    list(all = rep(TRUE,nrow(d)), unmeasured = empty, high_RNA = expressed,
         no_coding = d$clear_coding_0, no_gene = d$clear_all_0, gene_gap100 = d$clear_all_100,
         unmeasured_gap = d$clear_all_0 & empty,
         no_ATAC = valid, no_ATAC_high_RNA = valid & expressed,
         no_ATAC_gene_gap100 = valid & d$clear_all_100,
         no_ATAC_unmeasured_gap = valid & d$clear_all_0 & empty,
         no_ATAC_no_coding = valid & d$clear_coding_0,
         no_ATAC_remeasure_U = valid & d$kept_bp >= 12500L, marked_switches = d$both & d$flip)
}
rna_targets <- function(cohort) {
    if (!startsWith(cohort,"no_ATAC")) return(age_targets)
    setNames(paste0("full_",names(age_targets)),names(age_targets))
}
