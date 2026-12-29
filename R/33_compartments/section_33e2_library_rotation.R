# 33_compartments/section_33e2_library_rotation.R
# Does the age change in genotype effect differ in marked and unmarked bins?
# Unit  each of nine control rotations within a genotype assignment
# Inputs  33e1 saved row indices, per-library means, ranks and PC1 values
# Outputs  33_compartments/tables/crossfit_{folds,chromosomes,trajectory}.tsv,
#          crossfit_permutations.tsv.gz and crossfit_draws.rds
# Working directory  research/R. Rscript 33_compartments/section_33e2_library_rotation.R

suppressPackageStartupMessages(library(data.table))
source("32_promoters/prediction_error.R")
source("shared/precision.R")
setDTthreads(1L)
out <- "33_compartments/tables"
population <- readRDS(file.path(out, "crossfit_population.rds"))
pc <- population$pc
means <- population$means
classes <- dimnames(means)$class
measures <- dimnames(means)$measure
effects <- c("early_shift", "adult_shift", "interaction")
chrom <- population$chromosome
seed <- 92849L

# 33e2.1  Label three controls, rotate each through the held-out position ---
# Use every possible triple as controls. Six libraries make 20 assignments.
# The remaining three are treated as mutants, separately within each age.
labels <- t(combn(1:6, 3))
pair_id <- function(pair) paste(pair, collapse = "_")
source_labels <- apply(labels - 1L, 1, pair_id)
pair_codes <- apply(population$selected_pairs, 1, pair_id)
rotations <- lapply(seq_len(nrow(labels)), function(i) {
    controls <- labels[i, ]
    pairs <- vapply(controls, function(h) match(pair_id(setdiff(controls, h)), pair_codes), 1L)
    list(held = controls, selected = pairs, others = setdiff(1:6, controls))
})
observed <- rotations[[1L]]
print(observed)
stopifnot(identical(observed$held, 1:3), identical(observed$others, 4:6))

# 33e2.2  In the actual assignments the held control estimates the baseline
# for the selected bins. Record the three mutant observations separately.
details <- chromosome_rows <- list()
for (he in 1:3) for (ha in 1:3) {
    se <- observed$selected[he]
    sa <- observed$selected[ha]
    indices <- population$assignments[[se, sa]]$index
    profiles <- means[se, sa, , , ]
    keys <- CJ(class = classes, measure = measures, sorted = FALSE)
    keys[, `:=`(held_P13 = he, held_adult = ha, n = lengths(indices)[class])]
    i <- match(keys$class, classes)
    j <- match(keys$measure, measures)
    value <- function(lib) profiles[cbind(i, j, lib)]
    keys[, `:=`(P13_holdout = value(he), P13_mut1 = value(4L), P13_mut2 = value(5L), P13_mut3 = value(6L),
                adult_holdout = value(ha + 6L), adult_mut1 = value(10L), adult_mut2 = value(11L), adult_mut3 = value(12L))]
    keys[, early_shift := (P13_mut1 + P13_mut2 + P13_mut3) / 3 - P13_holdout]
    keys[, adult_shift := (adult_mut1 + adult_mut2 + adult_mut3) / 3 - adult_holdout]
    keys[, interaction := adult_shift - early_shift]
    tag <- paste(he, ha)
    details[[tag]] <- keys
    early <- (pc[, 4] + pc[, 5] + pc[, 6]) / 3 - pc[, he]
    adult <- (pc[, 10] + pc[, 11] + pc[, 12]) / 3 - pc[, 6 + ha]
    chromosome_rows[[tag]] <- rbindlist(lapply(classes, function(name) {
        take <- indices[[name]]
        values <- cbind(early[take], adult[take])
        if (name == "AB_difference") {
            ref <- indices$AB_comparator
            values <- values - cbind(early[ref], adult[ref])
        }
        totals <- matrix(0, 19, 2L)
        sums <- rowsum(values, chrom[take])
        totals[as.integer(rownames(sums)), ] <- sums
        data.table(class = name, held_P13 = he, held_adult = ha, chrom = 1:19,
                   n = tabulate(chrom[take], 19), sum_early = totals[, 1], sum_adult = totals[, 2])
    }))
}
folds <- rbindlist(details)
blocks <- rbindlist(chromosome_rows)
print(folds[class == "AB_both" & measure == "PC1"])
write_precise(folds, file.path(out, "crossfit_folds.tsv"))
write_precise(blocks, file.path(out, "crossfit_chromosomes.tsv"))

# 33e2.3  A sharp null of no genotype effect permits assigning labels --------
# separately within each age. Repeat the selecting pairs, matching,
# held-out comparison and nine-fold averaging for all 400 assignments.
held_effect <- function(values, held, mutant) {
    (values[, , mutant[1]] + values[, , mutant[2]] + values[, , mutant[3]]) / 3 - values[, , held]
}
permuted_effect <- function(young, mature) {
    early <- adult <- matrix(0, length(classes), length(measures), dimnames = list(classes, measures))
    for (u in 1:3) for (v in 1:3) {
        p <- means[young$selected[u], mature$selected[v], , , ]
        early <- early + held_effect(p, young$held[u], young$others)
        adult <- adult + held_effect(p, 6L + mature$held[v], 6L + mature$others)
    }
    array(c(early, adult, adult - early) / 9, dim = c(length(classes), length(measures), 3L),
          dimnames = list(classes, measures, effects))
}
result <- array(NA_real_, c(20L, 20L, length(classes), length(measures), length(effects)),
                dimnames = list(source_labels, source_labels, classes, measures, effects))
for (e in 1:20) for (a in 1:20) result[e, a, , , ] <- permuted_effect(rotations[[e]], rotations[[a]])
stopifnot(!anyNA(result))

# 33e2.4  Resample complete chromosomes, using the same draws for each class
# Compute the ratio for each fold first. Average the nine ratios rather
# than weighting more heavily the folds that selected more observations.
draws <- chromosome_draws(1:19, seed = seed)
saveRDS(draws, file.path(out, "crossfit_draws.rds"))
chromosome_intervals <- function(rows) {
    by_fold <- function(field) matrix(rows[[field]], nrow = 19)
    stopifnot(all(by_fold("chrom") == 1:19))
    denominator <- draws %*% by_fold("n")
    stopifnot(all(denominator > 0))
    early <- rowMeans((draws %*% by_fold("sum_early")) / denominator)
    adult <- rowMeans((draws %*% by_fold("sum_adult")) / denominator)
    apply(cbind(early_shift = early, adult_shift = adult, interaction = adult - early),
          2, quantile, probs = c(.025, .975))
}

# 33e2.5  One-age tests change labels only at that age. Interactions use
# all assignments including the one observed. Count ties within 1e-10.
summary_rows <- permutations <- list()
assignment <- CJ(early_control_indices = source_labels, adult_control_indices = source_labels, sorted = FALSE)
for (name in classes) {
    ci <- chromosome_intervals(blocks[class == name])
    for (metric in measures) {
        key <- paste(name, metric)
        rows <- folds[class == name & measure == metric]
        estimates <- result[, , name, metric, ]
        permutations[[key]] <- cbind(data.table(class = name, measure = metric), assignment,
            as.data.table(lapply(effects, function(field) as.vector(t(estimates[, , field])))))
        setnames(permutations[[key]], 5:7, effects)
        summary_rows[[key]] <- rbindlist(lapply(effects, function(field) {
            x <- estimates[, , field]
            null <- switch(field, early_shift = x[, 1], adult_shift = x[1, ], interaction = as.vector(x))
            observed <- x[1, 1]
            stopifnot(abs(observed - mean(rows[[field]])) < 1e-12)
            interval <- if (metric == "PC1") ci[, field] else c(NA_real_, NA_real_)
            data.table(class = name, measure = metric, effect = field, min_n = min(rows$n), max_n = max(rows$n),
                  estimate = observed, min_fold = min(rows[[field]]), max_fold = max(rows[[field]]),
                  chrom_boot_025 = interval[1], chrom_boot_975 = interval[2], permutations = length(null),
                  n_ge = sum(null >= observed - 1e-10), n_le = sum(null <= observed + 1e-10),
                  n_abs_ge = sum(abs(null) >= abs(observed) - 1e-10))
        }))
    }
}
results <- rbindlist(summary_rows)
print(results[class %in% c("AB_both", "AB_difference") & effect == "interaction"])
write_precise(results, file.path(out, "crossfit_trajectory.tsv"))
write_precise(rbindlist(permutations), file.path(out, "crossfit_permutations.tsv.gz"))
cat("Saved all 400 label assignments and nine rotations per observed class in", out, "\n")
