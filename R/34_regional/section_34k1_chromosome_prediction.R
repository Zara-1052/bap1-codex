# 34_regional/section_34k1_chromosome_prediction.R
# Can H2AK119ub and compartment shifts predict distinct DNA changes elsewhere?
# Unit  one clean 25 kb bin. Each test set consists of a whole chromosome.
# Input  34f axis25.rds
# Outputs  34_regional/tables/axis25_{models,deltas,chromosomes}.tsv,
#          axis25_predictions.rds and axis25_eligibility.rds
# Working directory  research/R. Rscript 34_regional/section_34k1_chromosome_prediction.R

suppressPackageStartupMessages(library(data.table))
source("34_regional/axis_models.R")
out <- "34_regional/tables"
d <- regional_bins(out)
cat(nrow(d), "clean bins with", sum(d$ncg), "common CpGs\n")

# 34k1.1  What information is unique to each of the three changes? --------
# U is a change in H2AK119ub percentile. P is a shift in compartment
# score. K is a change in H3K36me2 percentile. All are mutant minus control.
# The adjusted comparison allows other histone and ATAC changes to enter
# first. It asks how much more of the DNA response each predictor explains.
u <- ub_change
p <- pc_change
k <- k36_change
models <- list(U = u, P = p, K = k, UP = c(u,p), UPK = c(u,p,k),
    baseline = pooled_fields, baseline_U = c(pooled_fields,u), baseline_P = c(pooled_fields,p),
    baseline_UP = c(pooled_fields,u,p), baseline_UPK = c(pooled_fields,u,p,k),
    adjust = adjust_fields, adjust_U = c(adjust_fields,u), adjust_P = c(adjust_fields,p),
    adjust_K = c(adjust_fields,k), adjust_UP = c(adjust_fields,u,p),
    adjust_UK = c(adjust_fields,u,k), adjust_PK = c(adjust_fields,p,k),
    adjust_UPK = c(adjust_fields,u,p,k))
tests <- model_pairs(
    c("P","U","UP","baseline_P","baseline_U","baseline_UP","adjust_PK","adjust_UK","adjust_UP","adjust"),
    c("UP","UP","UPK","baseline_UP","baseline_UP","baseline_UPK", rep("adjust_UPK",4L)))

# The ridge fit standardizes inside each training set with a penalty of
# 0.02 times its row count. Q² compares the squared error across withheld
# bins with variation about the common overall mean. The 3,000 resamples
# keep the fitted predictions fixed and weight chromosomes as blocks.
# Reproduce summation order because last-bit ties affect rank correlations.
whole <- regional_accuracy(d, adult_dna, models, tests, numerical_order = "release")
print(whole$changes[model2 == "adjust_UPK" & model1 != "adjust",
                    .(model1, outcome, delta_q2, p025, p975, chrom_better, chrom_total)])
# Inspect one region where the two models disagree on the classified sum.
observed <- d$adult_total_response
without_ub <- whole$predicted$adjust_PK[, "total"]
with_ub <- whole$predicted$adjust_UPK[, "total"]
example <- which.max(abs(with_ub - without_ub))
print(d[example, .(chrom, start, end, ncg, adult_ub_response, measured = observed[example],
                   no_ub = without_ub[example], full = with_ub[example])])
saveRDS(list(key = d[, .(chrom, start, end)], predictors = models, comparisons = tests,
             outcomes = adult_dna, predictions = whole$predicted, weights = whole$draws),
        file.path(out, "axis25_predictions.rds"))

# 34k1.2  Repeat within restricted regions and at different CpGs ---------
# A bin without a called peak can still have continuous histone signal.
# The last three rows of the design restrict sites inside each bin, so
# the DNA outcome changes too. The minimum is ten sites of that type.
populations <- list(all = rep(TRUE, nrow(d)), "100CG" = d$ncg >= 100L,
    marked_AB = d$both & d$flip, no_ub = d$ub_bp == 0L, non_genic = d$genes_bp == 0L,
    no_CGI = d$islands_bp == 0L, no_open = d$atac_bp == 0L,
    near = d$near_n >= 10L, far = d$far_n >= 10L, distal = d$distal_n >= 10L)
responses <- setNames(rep(list(adult_dna), length(populations)), names(populations))
for (subset in c("near","far","distal")) {
    labels <- c("mc","hmc","total")
    responses[[subset]] <- setNames(paste0(subset, "_", labels), labels)
}
eligible <- cbind(d[, .(chrom,start,end)], as.data.table(populations))
stopifnot(!anyNA(eligible))
saveRDS(list(eligible = eligible, outcomes = responses), file.path(out, "axis25_eligibility.rds"))
metrics <- list(all = whole$metrics)
gains <- list(all = whole$changes)
errors <- list(all = whole$errors)
for (population in setdiff(names(populations), "all")) {
    selected <- d[populations[[population]]]
    cat(population, nrow(selected), "bins\n")
    fit <- regional_accuracy(selected, responses[[population]], models, tests, numerical_order = "release")
    metrics[[population]] <- fit$metrics
    gains[[population]] <- fit$changes
    errors[[population]] <- fit$errors
}
results <- rbindlist(metrics, idcol = "cohort")
increments <- rbindlist(gains, idcol = "cohort")
print(increments[outcome == "total" & model2 == "adjust_UPK" & model1 == "adjust_PK"])
write_precise(results, file.path(out, "axis25_models.tsv"))
write_precise(increments, file.path(out, "axis25_deltas.tsv"))
write_precise(rbindlist(errors, idcol = "cohort"), file.path(out, "axis25_chromosomes.tsv"))
cat("Saved model scores, chromosome errors, eligibility and full-cohort forecasts in", out, "\n")
