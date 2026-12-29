# 36_architecture/section_36l5_reference_prediction.R
# Can normal contact maturation identify loci susceptible to altered DNA chemistry?
# Unit  one withheld megabase, predictions trained on every other chromosome
# Inputs  36l1 public scores and 36g1 regional effects
# Outputs  36_architecture/tables/{reference_models.tsv,reference_predictions.tsv.gz,
#          all_reference_predictions.rds,reference_design.rds}
# Working directory  research/R. Rscript 36_architecture/section_36l5_reference_prediction.R

suppressPackageStartupMessages(library(data.table))
source("36_architecture/regional_features.R")
source("36_architecture/held_chromosomes.R")
setDTthreads(1L)
out <- "36_architecture/tables"
features <- readRDS(file.path(out, "regional_features.rds"))
d <- features$regions
e <- features$effects
u <- after_export(readRDS(file.path(out, "public_profiles.rds"))$u10_near)
stopifnot(identical(d$idx, u$idx))
changes <- list(B6 = cbind(CpG = features$axes$mature, range = u$B56 - u$B14),
                F1 = cbind(CpG = features$axes$h_age, range = u$F56 - u$F14))
targets <- list(control_age = e$hmc$controlAge, interaction = e$hmc$interaction, adult = e$hmc$adult,
                adult_mc = e$mc$adult, adult_total = e$total$adult)
comparisons <- data.table(before = c("base","base","base","CpG","CpG","range"),
                          after = c("CpG","range","both","range","both","both"))

# 36l5.1  Compare two independent normal predictors ---------------------
# These two changes are known without using mutant measurements. The
# regression still learns from the Bap1 phenotype on training chromosomes.
# Include an intercept-only case to isolate each predictor's information.
x <- changes$B6
y <- targets$adult
use <- is.finite(y)
both <- ridge_by_chromosome(y[use], x[use, ], d$chrom[use], penalty = 25)
cat("Joint normal changes, adult 5hmCG Q²", prediction_q2(y[use], both$prediction), "\n")
print(head(both$coefficients))

# 36l5.2  Specify progressively more information about the same regions ---
# The normal state terms and cell-type terms use the main cohort even
# in the F1 sensitivity. F1 replaces the change predictors only.
local <- d[, .(mean_cpg = neighbor_mean(cpg)), by = chrom]
sequence <- cbind(central = log(d$cpg), nearby = log(local$mean_cpg))
reference_mean <- cbind(partners = d$raw_B14 + d$raw_B56, range = u$B14 + u$B56)
squared <- standardize_mb(cbind(sequence, reference_mean))^2
colnames(squared) <- paste0(colnames(squared), "_squared")
state <- cbind(sequence, reference_mean, squared)
classes <- c("Astm","MLIm","PC2m","Oligm")
types <- cbind(state, as.matrix(d[, paste0("raw_", classes), with = FALSE]),
               as.matrix(u[, ..classes]))
shared <- c("pc","transAB","u10_near","ub","ac","me3")
adult <- c("atac","RNA_sum","RNA_sub","k36me2","k36me3")
baseline <- cbind(feature_columns(e, shared, c("P12avg","base")), feature_columns(e, adult, "base"))
early <- feature_columns(e, c("pc","transAB","u10_near","ac","ub","me3","hmc","mc"), c("P12avg","P13"))
genotype <- feature_columns(e, c(shared, adult), "adult")
backgrounds <- list(none = cbind(constant = rep(0,nrow(d))), state = state, other_types = types,
               lab_early = cbind(types, early), lab_pooled = cbind(types, baseline),
               lab_plus_changes = cbind(types, baseline, genotype))
additions <- list(base = character(), CpG = "CpG", range = "range", both = c("CpG","range"))
predictions <- data.table(idx = d$idx)
all_predictions <- results <- fits <- samples <- list()

# 36l5.3  Withhold one chromosome and compute the incremental gain ---------
# Exclude backgrounds that include early DNA when the target contains
# an early DNA contrast. Reuse the forecasts and denominator across all
# chromosome resamples. Negative held-out performance remains visible.
for (target in names(targets)) {
    value <- targets[[target]]
    ok <- is.finite(value)
    y <- value[ok]
    chromosome <- d$chrom[ok]
    draws <- chromosome_draws(chromosome, 4000L, 7604L)
    samples[[target]] <- list(indices = d$idx[ok], draws = draws)
    for (background in names(backgrounds)) {
        if (background == "lab_early" && target %in% c("control_age","interaction")) next
        if (background == "lab_plus_changes" && target == "control_age") next
        for (source in names(changes)) {
            if (source == "F1" && !background %in% c("none","state","other_types")) next
            methods <- "ridge"
            if (target == "adult" && source == "B6" && background %in% c("state","other_types","lab_plus_changes")) {
                methods <- c(methods,"tree")
            }
            for (method in methods) {
                predictor <- if (method == "ridge") ridge_by_chromosome else boost_by_chromosome
                loss <- list()
                for (name in names(additions)) {
                    selected <- changes[[source]][, additions[[name]], drop = FALSE]
                    x <- cbind(backgrounds[[background]], selected)[ok, , drop = FALSE]
                    fit <- predictor(y, x, chromosome)
                    key <- paste(target, background, source, method, name, sep = "__")
                    all_predictions[[key]] <- fit$prediction
                    if (method == "ridge") fits[[key]] <- fit$coefficients
                    if (method == "ridge" && source == "B6") {
                        values <- rep(NA_real_, length(ok))
                        values[ok] <- fit$prediction
                        set(predictions, j = paste(target, background, name, sep = "__"), value = values)
                    }
                    loss[[name]] <- (fit$prediction - y)^2
                }
                for (j in seq_len(nrow(comparisons))) {
                    test <- comparisons[j]
                    delta <- prediction_gain(y, chromosome, loss[[test$before]], loss[[test$after]], draws)
                    row <- cbind(target = target, background = background, reference = source,
                          method = method, test, n = length(y), q2 = delta$Q2, gain = delta$gain,
                          lo = delta$chr_lo, hi = delta$chr_hi, positive_chr = delta$n_better)
                    results[[length(results)+1L]] <- row
                }
            }
        }
    }
    cat(target, "on", length(y), "regions\n")
}
summary <- rbindlist(results)
print(summary[target == "adult" & reference == "B6" & method == "ridge" & before == "base" & after == "both"])
saveRDS(list(idx = d$idx, predictors = changes, terms = backgrounds, draws = samples, outcomes = targets,
             fits = fits), file.path(out, "reference_design.rds"))
saveRDS(all_predictions, file.path(out, "all_reference_predictions.rds"))
write_precise(summary, file.path(out, "reference_models.tsv"))
write_precise(predictions, file.path(out, "reference_predictions.tsv.gz"))
cat("Saved", nrow(summary), "normal-development prediction comparisons in", out, "\n")
