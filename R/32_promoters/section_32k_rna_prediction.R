# 32_promoters/section_32k_rna_prediction.R
# Can promoter contacts predict adult RNA changes beyond linear and local features?
# Unit  an eligible gene predicted without using its chromosome for training
# Inputs  32j adult VC-weighted, 3 by 3 promoter features
# Outputs  32_promoters/tables/models/ per-gene predictions, coefficients, accuracy,
#          chromosome errors, 3,000-draw intervals and residual associations
# Working directory  research/R. Rscript 32_promoters/section_32k_rna_prediction.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
source("32_promoters/promoter_models.R")
setDTthreads(1L)
tables <- "32_promoters/tables"
out <- file.path(tables, "models")
dir.create(out, showWarnings = FALSE)
source <- readRDS(feature_files(file.path(tables, "contacts")))
main <- source[audit_primary == TRUE]
program <- data.table(phase = c("pilot", "reserved", "full", "reserved", "full"),
                      method = c("ridge", "ridge", "ridge", "tree", "tree"))

# 32k.1  Inspect the first chromosome before comparing models -------------
# The promoter model uses activity at the TSS and its immediate vicinity.
# The linear model adds distance-weighted candidate activity, and the
# preference model then asks whether physical contact improves prediction.
print(source[, .(genes = .N, testable = sum(audit_testable > 0)), by = audit_primary])
print(predictor_names(main, predictor_groups$promoter))
one <- chromosome_folds(main$chrom, "full")[[1L]]
matrix <- as.matrix(main[, predictor_names(main, predictor_groups$promoter), with = FALSE])
fit <- fit_promoter(matrix, main$adult_lfc, one$train, one$test, "ridge")
print(head(data.table(main[one$test, .(name, chrom, tss, adult_lfc)], predicted = fit$prediction)))
write_precise(source, file.path(out, "primary_gene_predictors.tsv.gz"))
variables <- rbindlist(lapply(names(predictor_groups), function(model) {
    data.table(model, field = predictor_names(main, predictor_groups[[model]]))
}))
fwrite(variables, file.path(out, "predictors.tsv"), sep = "\t")

# 32k.2  Preserve the pilot and reserved comparisons separately -------------
# The pilot uses 14 chromosomes, the reserved test uses the remaining
# five, and the final comparison omits each of the 19 chromosomes in turn.
for (i in seq_len(nrow(program))) {
    phase <- program$phase[i]
    method <- program$method[i]
    eligible <- if (phase == "pilot") main[!chrom %in% holdout] else main
    result <- predict_promoters(eligible, phase, method)
    predictions <- result$predictions
    accuracy <- model_accuracy(predictions, names(predictor_groups))
    draws <- chromosome_draws(predictions$chrom)
    changes <- compare_predictions(predictions, model_pairs, draws)
    correlations <- residual_associations(eligible, predictions)
    cat(phase, method, nrow(predictions), "held-out genes\n")
    print(accuracy)
    print(changes$changes[model1 %in% c("linear", "background")])
    tag <- paste0("_main_", phase, "_", method)
    write_precise(accuracy, file.path(out, paste0("model", tag, ".tsv")))
    write_precise(changes$changes, file.path(out, paste0("improvement", tag, ".tsv")))
    write_precise(changes$chromosomes, file.path(out, paste0("chromosomes", tag, ".tsv")))
    write_precise(correlations, file.path(out, paste0("associations", tag, ".tsv")))
    write_precise(predictions, file.path(out, paste0("predictions", tag, ".tsv.gz")))
    if (method == "ridge") {
        write_precise(result$coefficients, file.path(out, paste0("coefficients", tag, ".tsv.gz")))
        saveRDS(draws, file.path(out, paste0(phase, "_chromosome_draws.rds")))
    }
}
cat("Saved the promoter prediction comparisons in", out, "\n")
