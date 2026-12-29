# 34_regional/section_34l2_age_prediction.R
# Does early PC1 add information once the adult position and early DNA are known?
# Unit  a 25 kb region, with its entire chromosome withheld from training
# Input  34f axis25.rds
# Outputs  34_regional/tables/age_{models,model_gains,independent_baseline}.tsv,
#          age_{chromosomes,batch_errors}.tsv and age_design.rds
# Working directory  research/R. Rscript 34_regional/section_34l2_age_prediction.R

suppressPackageStartupMessages(library(data.table))
source("34_regional/age_fields.R")
out <- "34_regional/tables"
d <- regional_bins(out)
cat(nrow(d), "eligible bins\n")

# 34l2.1  Separate early predictive information from adult correlates ----
# The early predictors include pooled levels and genotype changes of
# three marks. Add either early PC1 or early DNA and then both. The
# broader current set includes adult signals and the early mark changes.
early <- c(early_state, early_marks)
models <- list(early_static = early_state, early_local = early, early_map = c(early,early_pc),
    early_DNA = c(early,early_dna), early_DNA_map = c(early,early_dna,early_pc),
    early_PC1 = early_pc, adult_PC1 = pc_change, both_PC1 = c(early_pc,pc_change),
    current = current_fields, current_early = c(current_fields,early_pc),
    current_adult = c(current_fields,pc_change), current_both = c(current_fields,early_pc,pc_change))
for (name in c("current","current_early","current_adult","current_both")) {
    models[[paste0(name,"_history")]] <- c(models[[name]],early_dna)
}
tests <- model_pairs(
    c("early_static","early_local","early_DNA","early_map","early_PC1","adult_PC1",
      "current","current","current_early","current_adult","current_early_history","current_adult_history"),
    c("early_local","early_map","early_DNA_map","early_DNA_map","both_PC1","both_PC1",
      "current_early","current_adult","current_both","current_both","current_both_history","current_both_history"))
all_bins <- regional_accuracy(d, age_targets, models, tests, numerical_order = "release")
print(all_bins$changes[outcome == "fraction", .(model1, model2, delta_q2, p025, p975, chrom_better)])

# 34l2.2  Does the comparison depend on gene content or switching? --------
# Refit inside each population. 'Marked' uses both ages of H3K27me3.
# The original control switch is defined by positive P13 and negative adult PC1.
population <- list(all = rep(TRUE,nrow(d)), genic = d$genes_bp > 0L, intergenic = d$genes_bp == 0L,
    persistent_me3 = d$both, marked_AB = d$both & d$flip, never_me3 = d$never,
    unmarked_AB = d$never & d$flip, non_switch = !d$flip)
metrics <- list(all = all_bins$metrics)
gains <- list(all = all_bins$changes)
errors <- list(all = all_bins$errors)
for (label in setdiff(names(population), "all")) {
    group <- d[population[[label]]]
    cat(label, nrow(group), "bins\n")
    fit <- regional_accuracy(group, age_targets, models, tests, numerical_order = "release")
    metrics[[label]] <- fit$metrics
    gains[[label]] <- fit$changes
    errors[[label]] <- fit$errors
}
write_precise(rbindlist(metrics, idcol = "cohort"), file.path(out,"age_models.tsv"))
write_precise(rbindlist(gains, idcol = "cohort"), file.path(out,"age_model_gains.tsv"))
write_precise(rbindlist(errors, idcol = "cohort"), file.path(out,"age_chromosomes.tsv"))

# 34l2.3  Add control methylation measured in a separate adult batch ------
# If the early map only marks a pre-existing adult difference, including
# measured baseline total and share can absorb its apparent contribution.
batch_tests <- model_pairs(c("early","adult"), c("both","both"))
split_gains <- split_errors <- batch_designs <- list()
for (batch in 1:2) {
    other <- 3L - batch
    base <- c(current_fields,early_dna,paste0("adult_",c("total","fraction"),"_control",other))
    predictors <- list(early = c(base,early_pc), adult = c(base,pc_change), both = c(base,early_pc,pc_change))
    targets <- setNames(paste0("adult_",names(age_targets),"_batch",batch), names(age_targets))
    batch_designs[[batch]] <- list(models = predictors, outcomes = targets)
    fit <- regional_accuracy(d, targets, predictors, batch_tests, numerical_order = "release")
    split_gains[[batch]] <- cbind(fit$changes, test_batch = batch, control_batch = other)
    split_errors[[batch]] <- cbind(fit$errors, test_batch = batch, control_batch = other)
}
independent <- rbindlist(split_gains)
print(independent[outcome %in% c("fraction","total")])
write_precise(independent, file.path(out, "age_independent_baseline.tsv"))
write_precise(rbindlist(split_errors), file.path(out, "age_batch_errors.tsv"))
saveRDS(list(models = models, tests = tests, cohorts = cbind(d[, .(chrom,start,end)], as.data.table(population)),
             batches = batch_designs), file.path(out,"age_design.rds"))
cat("Saved age comparisons and all held-out errors in", out, "\n")
