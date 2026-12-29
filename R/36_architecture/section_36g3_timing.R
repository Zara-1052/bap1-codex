# 36_architecture/section_36g3_timing.R
# Does early PC1 carry information about later DNA beyond adult PC1?
# Unit  an adult outcome at a withheld megabase, then an error gain by chromosome
# Inputs  36g1 regional measurements and 36g2 predictor sets
# Outputs  36_architecture/tables/{cross_time.tsv,timing.tsv,
#          timing_predictions.tsv.gz,timing_inputs.rds,timing_coefficients.tsv.gz}
# Working directory  research/R. Rscript 36_architecture/section_36g3_timing.R

suppressPackageStartupMessages(library(data.table))
source("36_architecture/regional_features.R")
source("36_architecture/held_chromosomes.R")
setDTthreads(1L)
out <- "36_architecture/tables"
features <- readRDS(file.path(out, "regional_features.rds"))
adult <- readRDS(file.path(out, "prediction_inputs.rds"))
d <- features$regions
effects <- features$effects
assays <- c("pc","transAB","u10_near","RNA_gene","hmc","fraction","total","ac","me3","ub")
targets <- c("hmc","fraction","total","RNA_sum")

# 36g3.1  Compare early and late associations on shared locations ----------
# Each pair of outcomes uses the intersection of their observed windows.
# Early Hi-C is P13. Early DNA and marks are P12. The assays are unpaired.
correlations <- list()
for (assay in assays) for (time in c("P13","adult")) {
    for (other in c(assays, "RNA_sum")) {
        x <- effects[[assay]][[time]]
        y <- effects[[other]]$adult
        ok <- is.finite(x + y)
        correlations[[length(correlations) + 1L]] <- data.table(assay, time = early_label(time),
            adult_assay = other, bins = sum(ok), r = cor(x[ok],y[ok]), rho = cor(x[ok],y[ok],method = "spearman"))
    }
}
cross_time <- rbindlist(correlations)
print(cross_time[assay == "pc" & adult_assay == "hmc"])

# 36g3.2  Hold out one chromosome at a time, keeping the cases fixed -------
# This test uses all windows with adult 5hmCG. The sequence background
# omits the local mean and uses only the central density and sub-bin counts.
# "trans" is now balanced trans A/B preference, distinct from trans / near.
columns <- list(sequence = adult$columns$seq[, 1:3], normal = adult$columns$reference,
    base_hic = adult$columns$baselineHiC,
    P12_CG = feature_columns(effects, c("hmc","mc"), c("P12avg","P13")),
    P12_hist = feature_columns(effects, c("ac","ub","me3"), c("P12avg","P13")),
    adult_hist = adult$columns$chromatin, RNA = adult$columns$RNA,
    young = feature_columns(effects, "pc", "P13"), adult = adult$columns$pc,
    range = feature_columns(effects, "u10_near", "P13"),
    trans = feature_columns(effects, "transAB", "P13"),
    range_adult = adult$columns$range, trans_adult = feature_columns(effects, "transAB", "adult"))
backgrounds <- list(no_other = "sequence", static = c("sequence","normal","base_hic"),
                    P12 = c("sequence","normal","P12_CG","P12_hist"),
                    adult = c("sequence","normal","base_hic","adult_hist","RNA"))
backgrounds$combined <- c(backgrounds$adult,"P12_CG","P12_hist")
additions <- list(baseline = character(), young = "young", adult = "adult", both = c("young","adult"),
                 young_all = c("young","range","trans"), adult_all = c("adult","range_adult","trans_adult"),
                 both_all = c("young","adult","range","trans","range_adult","trans_adult"))
comparisons <- data.table(without = c("baseline","baseline","baseline","adult","young","adult_all"),
                          with = c("young","adult","young_all","both","both","both_all"))
ok <- is.finite(effects$hmc$adult)
chromosome <- d$chrom[ok]
draws <- chromosome_draws(chromosome, 4000L, 1271L)
predictions <- data.table(idx = d$idx[ok])
for (target in targets) set(predictions, j = target, value = effects[[target]]$adult[ok])

# 36g3.3  Quantify each gain using the same chromosome draws ----------------
# A positive value means the added information reduced held-out error.
# The bootstrap keeps the fitted predictions and the observed means fixed.
details <- summary <- list()
for (target in targets) {
    y <- predictions[[target]]
    for (name in names(backgrounds)) {
        base <- backgrounds[[name]]
        if (target == "RNA_sum" && "RNA" %in% base) next
        loss <- list()
        for (addition in names(additions)) {
            x <- do.call(cbind, columns[c(base, additions[[addition]])])
            fit <- ridge_by_chromosome(y, x[ok, , drop = FALSE], chromosome, 25)
            key <- paste(target, name, addition, sep = "_")
            loss[[addition]] <- (y - fit$prediction)^2
            set(predictions, j = key, value = fit$prediction)
            details[[key]] <- cbind(fit = key, fit$coefficients)
        }
        for (i in seq_len(nrow(comparisons))) {
            test <- comparisons[i]
            result <- prediction_gain(y, chromosome, loss[[test$without]], loss[[test$with]], draws)
            summary[[length(summary) + 1L]] <- cbind(target = target, background = name, test, result)
        }
    }
}
timing <- rbindlist(summary)
print(timing[target == "hmc" & without == "adult"])
saveRDS(list(idx = d$idx[ok], columns = columns, eligible = ok, backgrounds = backgrounds,
             additions = additions, comparisons = comparisons, draws = draws), file.path(out, "timing_inputs.rds"))
write_precise(cross_time, file.path(out, "cross_time.tsv"))
write_precise(timing, file.path(out, "timing.tsv"))
write_precise(predictions, file.path(out, "timing_predictions.tsv.gz"))
write_precise(rbindlist(details), file.path(out, "timing_coefficients.tsv.gz"))
cat("Saved", nrow(timing), "timing comparisons in", out, "\n")
