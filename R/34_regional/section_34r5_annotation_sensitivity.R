# 34_regional/section_34r5_annotation_sensitivity.R
# Would using only coding genes have changed conclusions for apparently intergenic bins?
# Unit  a 25 kb bin qualifying under one or both annotation releases
# Inputs  34q2 historical flags and final RNA, 34r1 and 34r4 designs
# Outputs  34_regional/tables/coding_only/{eligibility.rds,models.tsv,gains.tsv,
#          residual.tsv,errors.tsv,ablation_models.tsv,ablation_gains.tsv,ranks.tsv}
# Working directory  research/R. Rscript 34_regional/section_34r5_annotation_sensitivity.R
#
# The original investigators fixed the gene catalog before the downstream
# fits. These are new sensitivity estimates using their earlier population.

suppressPackageStartupMessages(library(data.table))
source("34_regional/rna_projection.R")
folder <- "34_regional/tables"
out <- file.path(folder,"coding_only")
dir.create(out,showWarnings = FALSE)
initial <- readRDS(file.path(folder,"historical_rna_flags.rds"))
final <- rna_inputs(folder)
design <- readRDS(file.path(folder,"rna_adjust_design.rds"))
ablation <- readRDS(file.path(folder,"rna_ablation_design.rds"))

# 34r5.1  Replace just the 'all genes' flags with the coding catalog --
# Corrections to the full annotation can only remove bins. Preserve their
# keys for comparing which genomic neighborhoods were affected.
for (k in bed_keys) stopifnot(all(initial[[k]] == final[[k]]))
earlier <- copy(final)
flags <- grep("^clear_all_",names(initial),value = TRUE)
for (field in flags) {
    stopifnot(!any(final[[field]] & !initial[[field]]))
    earlier[, (field) := initial[[field]]]
}
first <- rna_populations(earlier)
reported <- rna_populations(final)
affected <- names(first)[!vapply(names(first), function(label) identical(first[[label]],reported[[label]]), TRUE)]
sizes <- data.table(cohort = affected, coding_only = vapply(first[affected],sum,0),
                    all_genes = vapply(reported[affected],sum,0))
print(sizes)
saveRDS(list(keys = final[, ..bed_keys], coding_only = first, full = reported),
        file.path(out,"eligibility.rds"))

# 34r5.2  Repeat the affected 34r3 comparisons in those larger groups ----
models <- gains <- residuals <- errors <- list()
for (label in affected) {
    fit <- rna_forecasts(earlier,first[[label]],label,design$models,design$tests)
    models[[label]] <- fit$metrics
    gains[[label]] <- fit$changes
    residuals[[label]] <- fit$residual
    errors[[label]] <- fit$errors
}
write_precise(rbindlist(models,idcol = "cohort"),file.path(out,"models.tsv"))
write_precise(rbindlist(gains,idcol = "cohort"),file.path(out,"gains.tsv"))
write_precise(rbindlist(residuals,idcol = "cohort"),file.path(out,"residual.tsv"))
write_precise(rbindlist(errors,idcol = "cohort"),file.path(out,"errors.tsv"))

# 34r5.3  Separate omission of remote genes from presence of local RNA ----
# In 34r4 only the 100 kb gene gap depends on this distinction.
remote <- earlier[clear_all_100 == TRUE]
fit <- regional_accuracy(remote,ablation$targets,ablation$terms,ablation$tests,numerical_order = "release")
print(fit$changes[outcome == "fraction" & model1 == "base_allRNA"])
write_precise(cbind(cohort = "remote",fit$metrics),file.path(out,"ablation_models.tsv"))
write_precise(cbind(cohort = "remote",fit$changes),file.path(out,"ablation_gains.tsv"))
write_precise(cbind(cohort = "remote",fit$errors),file.path(out,"ablation_errors.tsv"))
write_precise(cbind(cohort = "remote",rna_correlations(remote)),file.path(out,"ranks.tsv"))
cat("Saved coding-only sensitivity results in",out,"\n")
