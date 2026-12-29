# 34_regional/joint_marks.R
# Joint measurements used to distinguish chromatin level from change.
source("34_regional/rna_inputs.R")
source("shared/measurements.R")
ub_level <- "adult_ub_meanrank"
k36_level <- "adult_k36me2_meanrank"
k36_control <- "adult_k36me2_baseline"
joint_outcomes <- c("adult_total_response","adult_fraction_response","emseq_CAC","wgbs_CAC","wgc_delta_pool")
chromatin_terms <- c(setdiff(adjust_fields,c(ub_level,k36_level)),pc_change)
paired_terms <- function(u,k) paste0(u,"_by_",k)

# Make the six-pair sensitivity and both sets of products available
# to each analysis. The 25 kb value for a pilot context is missing
# unless all four pilot animal pairs have usable measurements.
joint_inputs <- function(folder = "34_regional/tables") {
    d <- rna_inputs(folder)
    pilot <- readRDS(file.path(folder,"pilot_tests.rds"))
    extra <- readRDS(file.path(folder,"joint_mark_ranks.rds"))
    for (key in bed_keys) stopifnot(all(pilot[[key]] == d[[key]]),all(extra$keys[[key]] == d[[key]]))
    d[, (joint_outcomes[3:5]) := pilot[, joint_outcomes[3:5],with = FALSE]]
    x <- extra$ranks$six
    ctrl <- replicate_means(x$ctrl)
    mut <- replicate_means(x$mut)
    d[, k_all := mut - ctrl]
    d[, k_all_level := .5 * (ctrl + mut)]
    for (field in c(ub_change,k36_change,ub_level,k36_level,"k_all","k_all_level",pc_change)) {
        d[, (paste0(field,"_sq")) := get(field)^2]
    }
    for (u in c(ub_change,ub_level)) for (k in c(k36_change,k36_level,"k_all","k_all_level")) {
        d[, (paired_terms(u,k)) := get(u) * get(k)]
    }
    list(data = d,ranks = extra$ranks)
}
