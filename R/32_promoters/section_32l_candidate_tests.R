# 32_promoters/section_32l_candidate_tests.R
# Do different contact or regulatory definitions alter held-out prediction?
# Unit  a gene passing the main and alternative masks, measured in the same split
# Inputs  32j features including alternative contact widths and locations
# Outputs  32_promoters/tables/models/sensitivity_*.tsv, coefficients and intersections
# Working directory  research/R. Rscript 32_promoters/section_32l_candidate_tests.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
source("32_promoters/promoter_models.R")
setDTthreads(1L)
tables <- "32_promoters/tables"
contacts <- file.path(tables, "contacts")
out <- file.path(tables, "models")
dir.create(out, showWarnings = FALSE)
base <- readRDS(feature_files(contacts))
options <- unique(fread(file.path(tables, "feature_eligibility.tsv"))[, .(age, method, width, variant, label)])
models <- predictor_groups[c("linear","preference","both","background","background_pref","all")]
pairs <- data.table(model1 = c("linear","preference","linear","background","background_pref","background"),
                    model2 = c("preference","both","both","background_pref","all","all"))
signals <- c("dyn_reg_20_1000", "pref_reg_20_1000_diff", "linear_reg_20_1000_diff", "background_quiet_20_1000_diff")

# 32l.1  A spatial restriction may leave some otherwise eligible genes
# without observations of that subtype. Keep those genes in the model and
# report the number with at least one such candidate, not a reselected set.
for (tag in c("general", "ice")) {
    settings <- if (tag == "general") options[method != "ice"] else options[method == "ice"]
    phases <- if (tag == "general") c("pilot", "reserved", "full") else c("reserved", "full")
    intersections <- list()
    for (phase in phases) {
        changes <- ranks <- coefficients <- list()
        for (spec in settings$label) {
            d <- readRDS(file.path(contacts, paste0("features_", spec, ".rds")))
            stopifnot(identical(d$name, base$name))
            included <- d$audit_primary & base$audit_primary
            if (phase == "pilot") included <- included & !d$chrom %in% holdout
            held <- if (phase == "reserved") included & d$chrom %in% holdout else included
            intersections[[paste(phase, spec)]] <- data.table(phase, spec, name = d$name, eligible = included,
                                            evaluated = held, testable = d$audit_testable > 0L)
            selected <- d[included]
            predicted <- predict_promoters(selected, phase, groups = models)
            test <- predicted$predictions
            stopifnot(identical(test$name, d$name[held]))
            metrics <- model_accuracy(test, names(models))
            gain <- compare_predictions(test, pairs)$changes
            gain[, c("spec", "n_testable", "q2_baseline") :=
                 .(spec, sum(d$audit_testable[held] > 0), metrics$q2[match(model1, metrics$model)])]
            changes[[spec]] <- gain
            if (phase != "reserved") {
                beta <- predicted$coefficients[grepl("^(pref|dyn)", predictor)]
                beta[, spec := spec]
                coefficients[[spec]] <- beta
            }

            # 32l.2  Correlate with the actual RNA effect and with each
            # prediction error. The model never trained on the tested genes.
            ranks[[spec]] <- rbindlist(lapply(signals, function(field) {
                value <- d[[field]][held]
                data.table(spec, metric = field, n = nrow(test), rna = cor(value, test$y, method = "spearman"),
                           after_linear = cor(value, test$y - test$linear, method = "spearman"),
                           after_background = cor(value, test$y - test$background, method = "spearman"))
            }))
            cat(tag, phase, spec, nrow(test), "tested,", sum(d$audit_testable[held] > 0L), "with candidate\n")
        }
        suffix <- paste0(tag, "_", phase, ".tsv")
        write_precise(rbindlist(changes), file.path(out, paste0("sensitivity_", suffix)))
        write_precise(rbindlist(ranks), file.path(out, paste0("sensitivity_ranks_", suffix)))
        if (length(coefficients)) write_precise(rbindlist(coefficients), file.path(out, paste0("sensitivity_betas_", suffix, ".gz")))
    }
    saveRDS(rbindlist(intersections), file.path(out, paste0("sensitivity_", tag, "_membership.rds")))
}
cat("Saved cross-chromosome sensitivities and the tested gene identities in", out, "\n")
