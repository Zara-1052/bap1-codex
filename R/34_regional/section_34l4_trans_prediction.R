# 34_regional/section_34l4_trans_prediction.R
# Do trans preferences improve prediction after accounting for local chromatin?
# Unit  one 100 kb bin, with its entire chromosome withheld for prediction
# Input  34l3 trans_axis_profile.rds
# Outputs  34_regional/tables/trans_axis_{models,improvement,errors}.tsv
# Working directory  research/R. Rscript 34_regional/section_34l4_trans_prediction.R

suppressPackageStartupMessages(library(data.table))
source("34_regional/age_fields.R")
source("34_regional/label_contrasts.R")
out <- "34_regional/tables"
x <- readRDS(file.path(out,"trans_axis_profile.rds"))
cat(nrow(x), "eligible 100 kb bins\n")

# 34l4.1  Separate early information from an adult association ------------
# Add the P13 trans change to an early map and early chromatin model.
# Then condition on both maps, early DNA and adult chromatin, testing
# how much each trans measurement adds with the other age already present.
trans_models <- function(method) {
    early_shift <- paste0("d_P13_",method)
    adult_shift <- paste0("d_adult_",method)
    levels <- paste("m",contact_ages,method,sep = "_")
    base <- c(early_state,early_marks,early_dna,early_pc,levels[1])
    both <- c(current_fields,early_dna,early_pc,pc_change,levels)
    list(early_trans = early_shift, adult_trans = adult_shift, both = c(early_shift,adult_shift),
        early_base = base, early_plus = c(base,early_shift),
        full = both, full_E = c(both,early_shift), full_A = c(both,adult_shift),
        full_both = c(both,early_shift,adult_shift))
}
comparisons <- model_pairs(
    c("early_trans","adult_trans","early_base","full","full","full","full_E","full_A"),
    c("both","both","early_plus","full_E","full_A","full_both","full_both","full_both"))
main_method <- "balanced_AoverB"
first <- regional_accuracy(x, age_targets, trans_models(main_method), comparisons, numerical_order = "release")
print(first$changes[outcome == "fraction"])

# 34l4.2  Repeat with activity-based partners and raw contact counts -------
# A shared conclusion across these comparisons is less dependent on
# which partners define an active region or how marginal depth is handled.
scores <- list(balanced_AoverB = first$metrics)
changes <- list(balanced_AoverB = first$changes)
errors <- list(balanced_AoverB = first$errors)
for (method in setdiff(trans_metrics, main_method)) {
    fit <- regional_accuracy(x, age_targets, trans_models(method), comparisons, numerical_order = "release")
    scores[[method]] <- fit$metrics
    changes[[method]] <- fit$changes
    errors[[method]] <- fit$errors
}
gains <- rbindlist(changes, idcol = "method")
print(gains[model1 == "full" & model2 == "full_both" & outcome == "fraction"])
write_precise(rbindlist(scores, idcol = "method"), file.path(out,"trans_axis_models.tsv"))
write_precise(gains, file.path(out,"trans_axis_improvement.tsv"))
write_precise(rbindlist(errors, idcol = "method"), file.path(out,"trans_axis_errors.tsv"))
cat("Saved all trans model scores, gains and errors by chromosome in", out, "\n")
