# 33_compartments/section_33e1_select_controls.R
# Can never-marked controls match the two selecting PC1 values of marked switches?
# Unit  one 25 kb bin per selection, with repeated controls allowed
# Inputs  33a joint HOMER measurements and half-open control peak assignments
# Outputs  33_compartments/tables/{crossfit_population.rds,crossfit_pairs.tsv.gz,
#          crossfit_matching.tsv,blind_trajectory.tsv,blind_assignments.rds}
# Working directory  research/R. Rscript 33_compartments/section_33e1_select_controls.R

suppressPackageStartupMessages(library(data.table))
source("33_compartments/control_matching.R")
source("shared/precision.R")
setDTthreads(1L)
out <- "33_compartments/tables"
d <- readRDS(file.path(out, "pc1_bins.rds"))[clean == TRUE]
chromosome <- as.integer(sub("^chr", "", d$chrom))
pc <- as.matrix(d[, ..pc_fields])
limit <- .15
select <- t(combn(1:6, 2L))
stopifnot(all(chromosome %in% 1:19), !anyNA(pc))

# 33e1.1  Define a rank relative to the other bins on the same chromosome
# Give equal values their average rank. A_fraction in each library counts
# bins with PC1 strictly above zero, before any averaging across libraries.
percentile <- pc
for (k in 1:19) {
    rows <- which(chromosome == k)
    percentile[rows, ] <- apply(pc[rows, ], 2, rank, ties.method = "average") / length(rows)
}
means_for_pairs <- function(values) (values[, select[, 1L]] + values[, select[, 2L]]) / 2
early <- means_for_pairs(pc[, 1:6])
adult <- means_for_pairs(pc[, 7:12])

# 33e1.2  An example using controls 1 and 2 to keep control 3 unseen -------
# Cases move from positive to negative PC1. Compare each to a never-marked
# bin on the same chromosome within 0.15 in the plane of age-specific PC1.
example <- choose_trajectories(early[, 1L], adult[, 1L], d, chromosome, limit)
print(lengths(example$index))
pair <- example$pairs[1]
print(d[c(pair$case, pair$comparison), .(chrom, start, P13_me3_bp, adult_me3_bp,
                  P13_ctrl_M1, P13_ctrl_M2, P13_ctrl_M3, adult_ctrl_M1, adult_ctrl_M2, adult_ctrl_M3)])

# 33e1.3  Repeat membership selection even under hypothetical labels -------
# Fifteen possible selection pairs at each age give 225 combinations.
# Save the selected row numbers and twelve means before using any held
# samples. The nine actual combinations also retain genomic coordinates.
first <- trajectory_means(example, pc, percentile)
means <- array(NA_real_, c(15L, 15L, dim(first)),
               dimnames = c(list(early = NULL, adult = NULL), dimnames(first)))
assignments <- matrix(vector("list", 225L), 15L, 15L)
matching <- records <- list()
actual <- which(select[, 2] <= 3L)
for (se in 1:15) {
    for (sa in 1:15) {
        x <- early[, se]
        y <- adult[, sa]
        s <- if (se == 1L && sa == 1L) example else choose_trajectories(x, y, d, chromosome, limit)
        means[se, sa, , , ] <- trajectory_means(s, pc, percentile)
        assignments[[se, sa]] <- s
        if (!se %in% actual || !sa %in% actual) next

        he <- setdiff(1:3, select[se, ])
        ha <- setdiff(1:3, select[sa, ])
        q <- s$pairs$case
        r <- s$pairs$comparison
        key <- paste(he, ha)
        matching[[key]] <- data.table(held_P13 = he, held_adult = ha, n_target = length(s$index$AB_both),
          matched = length(q), unique_comparisons = uniqueN(r), early_bias = mean(x[q] - x[r]),
          adult_bias = mean(y[q] - y[r]), early_mae = mean(abs(x[q] - x[r])),
          adult_mae = mean(abs(y[q] - y[r])), max_error = max(abs(x[q] - x[r]), abs(y[q] - y[r])))
        records[[key]] <- data.table(held_P13 = he, held_adult = ha, chrom = d$chrom[q], case_start = d$start[q],
          comparison_start = d$start[r], case_early = x[q], case_adult = y[q], comparison_early = x[r],
          comparison_adult = y[r], distance = s$pairs$distance, ties = s$pairs$ties,
          first_tied_start = d$start[s$pairs$first])
    }
    cat("Completed", se, "of 15 early library pairs\n")
}
print(rbindlist(matching))
pairs <- rbindlist(records)
print(pairs[, .(ties = sum(ties > 1), nonfirst = sum(comparison_start != first_tied_start))])
write_precise(pairs, file.path(out, "crossfit_pairs.tsv.gz"))
write_precise(rbindlist(matching), file.path(out, "crossfit_matching.tsv"))
stopifnot(all(is.finite(means)))
saveRDS(list(keys = d[, .(chrom, start, end)], chromosome = chromosome, pc = pc,
             percentile = percentile, selected_pairs = select, means = means,
             assignments = assignments), file.path(out, "crossfit_population.rds"))

# 33e1.4  Select without genotype labels as a separate target population ---
# The older pooled rule sums six PC1 values before dividing. Retain its
# exact arithmetic, then check sign ties at the original 0.001 resolution.
pooled <- function(columns) Reduce("+", lapply(columns, function(i) pc[, i])) / length(columns)
measure_blind <- function(p, a) {
    groups <- choose_trajectories(p, a, d, chromosome, limit)
    profiles <- trajectory_means(groups, pc, percentile)[, "PC1", ]
    contrasts <- rbindlist(lapply(seq_len(nrow(profiles)), function(i) pc_interaction(profiles[i, ])))
    estimates <- cbind(data.table(class = rownames(profiles), n = lengths(groups$index)),
                       as.data.table(profiles), contrasts)
    list(groups = groups, table = estimates)
}
original <- measure_blind(pooled(1:6), pooled(7:12))
exact <- measure_blind(rowSums(round(1000 * pc[, 1:6])) / 6000,
                       rowSums(round(1000 * pc[, 7:12])) / 6000)
print(original$table[, .(class, n, interaction, ci_low, ci_high)])
write_precise(original$table, file.path(out, "blind_trajectory.tsv"))
write_precise(exact$table, file.path(out, "blind_trajectory_ticks.tsv"))
saveRDS(list(historical = original$groups, ticks = exact$groups), file.path(out, "blind_assignments.rds"))
cat("Saved all 225 pair selections, observed matches and pooled-age comparisons in", out, "\n")
