# 33_compartments/section_33i2_pc1_prediction.R
# Do earlier mark changes improve prediction of adult mutant minus control PC1?
# Unit  a 25 kb bin on a chromosome excluded from its own fit
# Inputs  33i1 predictors and cohort labels, 32k fitting and comparison functions
# Outputs  33_compartments/tables/pc_{scores,coefficients,model,chrom,delta,
#          early_measures}* and pc_auc_sensitivity.tsv
# Working directory  research/R. Rscript 33_compartments/section_33i2_pc1_prediction.R

suppressPackageStartupMessages(library(data.table))
source("32_promoters/promoter_models.R")
source("33_compartments/pc_ridge.R")
source("shared/precision.R")
setDTthreads(1L)
out <- "33_compartments/tables"
inputs <- readRDS(file.path(out, "pc_predictors.rds"))
features <- inputs$features
labels <- inputs$labels
populations <- c("switch", "pooled", "early")
algorithms <- c("ridge", "tree")
early <- c("start","earlyState","earlyPC","earlyDelta")
adult <- c("end","lateState","lateDelta")
include_neighbors <- function(names) c(names, paste0(names, "Near"))

# 33i2.1  State what a model can know when making its prediction ----------
# 'start' includes P13 control PC1 and the annotated start count. 'end'
# includes adult control PC1, also part of the response. Interpret the
# latter comparison as shared information, not a prospective forecast.
groups <- list(PC1_context = "start", early_ctrl = c("start","earlyState"),
      early_ctrl_dpc = c("start","earlyState","earlyPC"), early = early,
      early_region = include_neighbors(early),
      local_control = c("start","earlyState","end","lateState"),
      both_local = c(early, adult), both_region = include_neighbors(c(early, adult)),
      early_ctrl_near = include_neighbors(c("start","earlyState")),
      early_wo_pc = include_neighbors(c("earlyState","earlyDelta")),
      late_wo_pc = include_neighbors(c("lateState","lateDelta")),
      deltaP12_only = include_neighbors("earlyDelta"), deltaAdult_only = include_neighbors("lateDelta"))
models <- lapply(groups, function(prefix) predictor_names(features, prefix))
comparisons <- data.table(
    model1 = c("PC1_context","early_ctrl","early_ctrl_dpc","early","early_ctrl","early_ctrl_near",
               "local_control","both_local","early_region","early_wo_pc","early_wo_pc"),
    model2 = c("early_ctrl","early_ctrl_dpc","early","early_region","early_ctrl_near","early_region",
               "both_local","both_region","both_region","early_region","late_wo_pc"))
write_precise(rbindlist(lapply(models, function(fields) data.table(predictor = fields)), idcol = "model"),
              file.path(out, "pc_feature_names.tsv"))
print(models$early)
print(labels[switch == TRUE, .(bins = .N, large_shift = sum(higher), positive_mutant = sum(in_A))])

# 33i2.2  Estimate AUC from the oriented ranks, awarding half for a tie ----
# Higher predicted shifts should rank actual positive observations first.
# The two targets are a large shift and a positive adult mutant PC1.
auc <- function(flag, prediction) {
    n <- sum(flag)
    stopifnot(n > 0, n < length(flag), !anyNA(prediction))
    (sum(rank(prediction)[flag]) - n * (n + 1) / 2) / (n * (length(flag) - n))
}

# 33i2.3  Cross-fit every model using all other chromosomes ----------------
# The standardization, clipping at six training SD and ridge penalty are
# shared with 32k. The independent histogram tree uses the same folds.
fit_population <- function(f, d, population, algorithm) {
    y <- d$adult_change
    output <- d[, .(chrom, start, b100, P13_ctrl, P13_mut, P13_change,
                     adult_ctrl, adult_mut, adult_change, did, y = adult_change)]
    folds <- chromosome_folds(d$chrom, "full")
    coefficients <- accuracy <- list()
    for (name in names(models)) {
        fields <- models[[name]]
        x <- as.matrix(f[, ..fields])
        predicted <- rep(NA_real_, length(y))
        for (fold in folds) {
            # Use the historical order of the centered crossproducts.
            # Even two almost equal PC1 values can change a rank tie.
            example <- if (algorithm == "ridge") {
                pc_ridge(x, y, fold$train, fold$test)
            } else {
                fit_promoter(x, y, fold$train, fold$test, "tree")
            }
            predicted[fold$test] <- example$prediction
            if (algorithm == "ridge") {
                held <- unique(d$chrom[fold$test])
                coefficients[[paste(name, held)]] <- data.table(model = name, chrom = held,
                                                    coef = fields, effect = example$coefficients)
            }
        }
        stopifnot(all(is.finite(predicted)))
        output[, (name) := predicted]
        accuracy[[name]] <- data.table(cohort = population, model = name, bins = nrow(d),
                    p = ncol(x), chr = length(folds), q2 = prediction_q2(y, predicted),
                    rho = cor(y, predicted, method = "spearman"), auc_higher = auc(d$higher, predicted),
                    auc_in_A = auc(d$in_A, predicted), auc_higher_ticks = auc(d$higher_ticks, predicted),
                    auc_in_A_ticks = auc(d$in_A_ticks, predicted))
    }
    list(predictions = output, metrics = rbindlist(accuracy), coefficients = rbindlist(coefficients))
}
# Keep univariate associations at the same population boundaries.
associations <- function(f, d, population) {
    rbindlist(lapply(names(f), function(name) {
        values <- f[[name]]
        if (min(values) == max(values)) return(NULL)
        data.table(cohort = population, measurement = name, n = nrow(d),
                   rho_adult = cor(values, d$adult_change, method = "spearman"),
                   rho_interaction = cor(values, d$did, method = "spearman"),
                   higher_mean = mean(values[d$higher]), rest_mean = mean(values[!d$higher]),
                   higher_ticks = mean(values[d$higher_ticks]), rest_ticks = mean(values[!d$higher_ticks]))
    }))
}

# 33i2.4  Give the early-only eligibility test its own estimate ------------
# All three eligibility rules are unchanged at exact sign boundaries.
# The classification targets can change at equality, recorded separately.
sensitivity <- list()
for (algorithm in algorithms) {
    metrics <- list()
    for (population in populations) {
        take <- labels[[population]]
        stopifnot(identical(take, labels[[paste0(population, "_ticks")]]))
        d <- labels[take]
        f <- features[take]
        result <- fit_population(f, d, population, algorithm)
        metrics[[population]] <- result$metrics
        compare <- compare_predictions(result$predictions, comparisons)
        tag <- paste(population, algorithm, sep = "_")
        write_precise(result$predictions, file.path(out, paste0("pc_scores_", tag, ".tsv.gz")))
        write_precise(compare$changes, file.path(out, paste0("pc_delta_", tag, ".tsv")))
        write_precise(compare$chromosomes, file.path(out, paste0("pc_chrom_", tag, ".tsv")))
        if (algorithm == "ridge") {
            write_precise(result$coefficients, file.path(out, paste0("pc_coefficients_", tag, ".tsv.gz")))
            write_precise(associations(f, d, population), file.path(out, paste0("pc_early_measures_", population, ".tsv")))
        }
        cat(tag, nrow(d), "individually held-out predictions per model\n")
        print(result$metrics[model %in% c("early_ctrl", "early", "early_region", "both_region")])
    }
    summary <- rbindlist(metrics)
    write_precise(summary, file.path(out, paste0("pc_model_", algorithm, ".tsv")))
    sensitivity[[algorithm]] <- summary[, .(cohort, model, change_higher = auc_higher_ticks - auc_higher,
                                           change_in_A = auc_in_A_ticks - auc_in_A)]
}
write_precise(rbindlist(sensitivity, idcol = "algorithm"), file.path(out, "pc_auc_sensitivity.tsv"))
cat("Saved out-of-chromosome forecasts, models and threshold comparisons in", out, "\n")
