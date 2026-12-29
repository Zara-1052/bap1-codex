# 33_compartments/section_33f_held_subsets.R
# Do subsets selected for positive adult shifts retain the shift in unseen libraries?
# Unit  25 kb bin in a rotation holding one library aside in each of four cells
# Inputs  33a PC1 libraries, mask and both-age control H3K27me3 annotation
# Outputs  33_compartments/tables/held_{folds,summary,continuous,thresholds}.tsv
#          and held_assignments.rds
# Working directory  research/R. Rscript 33_compartments/section_33f_held_subsets.R

suppressPackageStartupMessages(library(data.table))
source("33_compartments/held_libraries.R")
source("32_promoters/prediction_error.R")
source("shared/precision.R")
setDTthreads(1L)
out <- "33_compartments/tables"
bins <- readRDS(file.path(out, "pc1_bins.rds"))
d <- bins[clean & both]
chromosome <- as.integer(sub("^chr", "", d$chrom))
pc <- as.matrix(d[, ..pc_fields])
threshold <- .2

# 33f.1  Inspect one held-out pair of mutants and pair of controls ---------
first <- held_values(pc, c(1L, 1L, 1L, 1L))
groups <- held_groups(first$fit, d$me3_shared_bp, threshold)
print(vapply(groups, sum, 1L))
i <- which(groups$higher & !groups$in_A)[1]
print(d[i, .(chrom, start, end, me3_shared_bp)])
print(rbind(selecting = first$fit[i, ], unseen = first$test[i, ]))

# 33f.2  Rotate all four cells and measure each selected population --------
# The historical single-library check used a strict floating-point sum
# at 0.2. Compare to the integer test at exactly 200 thousandths.
numbers <- summaries <- continuous <- assignments <- threshold_rows <- list()
for (j in seq_len(nrow(rotation_ids))) {
    ids <- rotation_ids[j]
    part <- held_values(pc, unlist(ids))
    take <- held_groups(part$fit, d$me3_shared_bp, threshold)
    stopifnot(all(vapply(take, sum, 1L) > 0))
    assignments[[j]] <- lapply(take, which)
    y <- part$test
    early <- y[, "young_mut"] - y[, "young_ctrl"]
    adult <- y[, "adult_mut"] - y[, "adult_ctrl"]
    interaction <- adult - early
    training <- round(part$fit[, "adult_mut"] - part$fit[, "adult_ctrl"], 6)
    original <- y[, "adult_mut"] > y[, "adult_ctrl"] + threshold
    exact <- round(1000 * y[, "adult_mut"]) - round(1000 * y[, "adult_ctrl"]) > round(1000 * threshold)
    changed <- which(take$all & original != exact)
    if (length(changed)) threshold_rows[[j]] <- cbind(ids, d[changed, .(chrom, start, end)],
             data.table(ctrl = y[changed, "adult_ctrl"], mut = y[changed, "adult_mut"],
                        historical = original[changed], ticks = exact[changed]))
    comparison <- function(z) cor(training[take$all], z[take$all])
    continuous[[j]] <- cbind(ids, data.table(r_adult = comparison(adult), r_early = comparison(early),
                                             r_interaction = comparison(interaction)))

    summaries[[j]] <- rbindlist(lapply(names(take), function(name) {
        z <- take[[name]]
        selected <- as.list(colMeans(part$raw[z, , drop = FALSE]))
        held <- as.list(colMeans(y[z, , drop = FALSE]))
        names(selected) <- paste0("select_", pc_cells)
        names(held) <- paste0("held_", pc_cells)
        cbind(data.table(subset = name), ids, data.table(n = sum(z)), as.data.table(selected),
              as.data.table(held), data.table(early_shift = mean(early[z]), adult_shift = mean(adult[z]),
               interaction = mean(interaction[z]), fraction_adult_mut_A = mean(y[z, "adult_mut"] > 0),
               fraction_adult_ctrl_A = mean(y[z, "adult_ctrl"] > 0),
               fraction_adult_delta_gt_02 = mean(original[z]), exact_gt_02 = mean(exact[z])))
    }))
    numbers[[j]] <- rbindlist(lapply(names(take), function(name) {
        z <- take[[name]]
        total <- numeric(19)
        sums <- rowsum(interaction[z], chromosome[z])
        total[as.integer(rownames(sums))] <- sums[, 1]
        data.table(subset = name, fold = j, chromosome = 1:19,
                   n = tabulate(chromosome[z], 19), sum_interaction = total)
    }))
}
folds <- rbindlist(summaries)
blocks <- rbindlist(numbers)
write_precise(folds, file.path(out, "held_folds.tsv"))
write_precise(rbindlist(continuous), file.path(out, "held_continuous.tsv"))
thresholds <- rbindlist(threshold_rows)
if (!nrow(thresholds)) thresholds <- data.table(rotation_ids[0], chrom = character(), start = integer(),
    end = integer(), ctrl = numeric(), mut = numeric(), historical = logical(), ticks = logical())
write_precise(thresholds, file.path(out, "held_thresholds.tsv"))
cat(nrow(thresholds), "bin by rotation threshold changes\n")

# 33f.3  Resample chromosomes while keeping the 81 assignments together ----
# For each resample compute all fold means, then give the folds equal
# weight. The interval describes chromosome variation in this panel.
draws <- chromosome_draws(1:19, seed = 721L)
result <- rbindlist(lapply(unique(folds$subset), function(name) {
    b <- blocks[subset == name]
    stopifnot(all(matrix(b$chromosome, nrow = 19) == 1:19))
    n <- draws %*% matrix(b$n, nrow = 19)
    stopifnot(all(n > 0))
    boost <- rowMeans((draws %*% matrix(b$sum_interaction, nrow = 19)) / n)
    ci <- quantile(boost, c(.025, .975))
    folds[subset == name, .(subset = name, n_min = min(n), n_max = max(n),
        early_shift = mean(early_shift), adult_shift = mean(adult_shift), interaction = mean(interaction),
        min_fold_interaction = min(interaction), max_fold_interaction = max(interaction),
        chrom_boot025 = ci[1], chrom_boot975 = ci[2], adult_mut_A = mean(fraction_adult_mut_A),
        adult_ctrl_A = mean(fraction_adult_ctrl_A), adult_delta_gt_02 = mean(fraction_adult_delta_gt_02),
        adult_gt_02_ticks = mean(exact_gt_02))]
}))
print(result)
write_precise(result, file.path(out, "held_summary.tsv"))
saveRDS(list(bins = d[, .(chrom, start, end)], rotations = rotation_ids, selected = assignments,
             blocks = blocks, weights = draws), file.path(out, "held_assignments.rds"))
cat("Saved all 81 rotations, membership and threshold corrections in", out, "\n")
