# 33_compartments/section_33h_trans_holdout.R
# Does the same subgroup show a larger shift in trans-contact preference?
# Unit  a 100 kb bin with at least one selected 25 kb compartment switch
# Inputs  33a PC1, 33g3 replicate trans scores and 33f library rotations
# Outputs  33_compartments/tables/trans_{at_switches,held_folds,correlation_folds}.tsv.gz,
#          trans_held_summary.tsv, trans_correlations.tsv and trans_selection.rds
# Working directory  research/R. Rscript 33_compartments/section_33h_trans_holdout.R

suppressPackageStartupMessages(library(data.table))
source("33_compartments/held_libraries.R")
source("shared/precision.R")
setDTthreads(1L)
out <- "33_compartments/tables"
bins <- readRDS(file.path(out, "pc1_bins.rds"))[clean & both]
reps <- readRDS(file.path(out, "trans/replicates.rds"))
keys <- c("chrom", "b100")
native <- c("balanced_A","balanced_AoverB","raw_AoverB","balanced_activeoverdepleted",
            "raw_activeoverdepleted","balanced_B","balanced_all")
threshold <- .2

# 33h.1  Each 100 kb parent contributes once, regardless of how many of
# its 25 kb children cross zero in the selecting controls.
bins[, parent := reps[bins, on = keys, which = TRUE]]
unmatched <- bins[is.na(parent)]
mapped <- bins[!is.na(parent)]
pc <- as.matrix(mapped[, ..pc_fields])
cat(nrow(bins), "marked,", nrow(unmatched), "without trans coverage\n")
complete_switches <- mapped[flip == TRUE, .(pc1change = mean(adult_change),
                  earlyPC1change = mean(P13_change)), by = keys]
profile <- merge(complete_switches, reps, by = keys, sort = TRUE)
stopifnot(nrow(profile) == nrow(complete_switches))
write_precise(profile, file.path(out, "trans_at_switches.tsv.gz"))

# 33h.2  Separate actual ratios, library z scores and within-library ranks
# Center and scale over all measurable bins before selecting a subgroup.
bases <- lapply(native, function(label) {
    x <- as.matrix(reps[, paste(pc_fields, label, sep = "_"), with = FALSE])
    stopifnot(all(is.finite(x)))
    x
})
standard <- lapply(bases, function(x) {
    centered <- sweep(x, 2, colMeans(x))
    sweep(centered, 2, sqrt(colMeans(centered^2)), "/")
})
percentile <- lapply(bases, function(x) apply(x, 2, rank, ties.method = "average") / nrow(x))
scores <- c(bases, standard, percentile)
names(scores) <- c(native, paste0("z_", native), paste0("rank_", native))
metrics <- c("PC1", names(scores))

# 33h.3  Average only the children that qualify within each rotation -------
# Every held-out column comes from the same library as its PC1 column.
# Keep integer sums to test exact ties at 0 and 0.2 separately.
parent_holdout <- function(ids) {
    z <- held_values(pc, ids)
    selected <- z$fit[, 1] > 0 & z$fit[, 3] < 0
    group <- mapped$parent[selected]
    aggregate <- function(x) rowsum(x[selected, , drop = FALSE], group, reorder = TRUE)
    number <- as.vector(aggregate(matrix(1L, nrow(pc), 1)))
    fit <- aggregate(z$fit) / number
    held <- aggregate(z$test) / number
    ticks <- aggregate(round(2000 * z$fit))
    bins <- as.integer(rownames(fit))
    stopifnot(identical(bins, sort(unique(group))))
    columns <- ids + c(0L, 3L, 6L, 9L)
    values <- array(NA_real_, c(length(bins), 4L, length(metrics)), dimnames = list(NULL, pc_cells, metrics))
    values[, , 1] <- held
    for (metric in names(scores)) values[, , metric] <- scores[[metric]][bins, columns]
    early <- fit[, 2] - fit[, 1]
    adult <- fit[, 4] - fit[, 3]
    key <- reps[bins, ..keys]
    key[, `:=`(n = number, early = early, adult = adult, mutant_PC1 = fit[, 4],
               higher = adult > threshold, in_A = fit[, 4] > 0, in_B = fit[, 4] < 0,
               higher_ticks = (ticks[, 4] - ticks[, 3]) > 2000 * threshold * number,
               in_A_ticks = ticks[, 4] > 0, in_B_ticks = ticks[, 4] < 0)]
    list(keys = key, values = values)
}
example <- parent_holdout(rep(1L, 4))
print(example$keys[1:3])
print(example$values[1, , c("PC1","balanced_AoverB")])

# 33h.4  Compare selection and evaluation without reusing a library --------
# Rank ties get the mean rank. The second analysis tests how much the
# membership decision changes when the selectors are treated as exact.
report_subsets <- function(d, values, ticks = FALSE) {
    higher <- if (ticks) d$higher_ticks else d$higher
    in_A <- if (ticks) d$in_A_ticks else d$in_A
    in_B <- if (ticks) d$in_B_ticks else d$in_B
    subsets <- list(all = rep(TRUE, nrow(d)), higher = higher, rest = !higher,
                    in_A = in_A, in_B = in_B, higher_in_A = higher & in_A)
    rbindlist(lapply(names(subsets), function(name) {
        take <- subsets[[name]]
        means <- colMeans(values[take, , , drop = FALSE], dims = 1L)
        early <- means[2, ] - means[1, ]
        adult <- means[4, ] - means[3, ]
        data.table(subset = name, measure = metrics, n = sum(take), early_ctrl = means[1, ],
                   early_mut = means[2, ], adult_ctrl = means[3, ], adult_mut = means[4, ],
                   early_shift = early, adult_shift = adult, interaction = adult - early)
    }))
}
holdout_correlations <- function(d, values) {
    early <- values[, 2, ] - values[, 1, ]
    adult <- values[, 4, ] - values[, 3, ]
    report <- function(outcome, selecting, evaluated) {
        rho <- as.numeric(cor(selecting, evaluated, method = "spearman"))
        data.table(outcome, measure = metrics, n = length(selecting), spearman = rho)
    }
    rbind(report("adult", d$adult, adult), report("early", d$early, early),
          report("interaction", d$adult - d$early, adult - early))
}
entries <- tables <- tables_exact <- correlation <- list()
for (j in seq_len(nrow(rotation_ids))) {
    id <- copy(rotation_ids[j])
    setnames(id, paste0("held_", names(id)))
    x <- if (j == 1L) example else parent_holdout(unlist(id))
    entries[[j]] <- x$keys
    tables[[j]] <- cbind(id, report_subsets(x$keys, x$values))
    tables_exact[[j]] <- cbind(id, report_subsets(x$keys, x$values, ticks = TRUE))
    correlation[[j]] <- cbind(id, holdout_correlations(x$keys, x$values))
}
saveRDS(list(rotations = rotation_ids, selected = entries, unmatched = unmatched),
        file.path(out, "trans_selection.rds"))
changes <- rbindlist(entries, idcol = "fold")[higher != higher_ticks | in_A != in_A_ticks | in_B != in_B_ticks]
cat(nrow(changes), "threshold differences across rotations\n")
write_precise(changes, file.path(out, "trans_ties.tsv"))

# 33h.5  A fold range reuses many animals and many genomic locations --------
# Average once per rotation and report the range of the interactions.
collect <- function(rows, suffix) {
    d <- rbindlist(rows)
    estimates <- d[, .(n_min = min(n), n_max = max(n), early = mean(early_shift),
                       adult = mean(adult_shift), interaction = mean(interaction),
                       min_interaction = min(interaction), max_interaction = max(interaction)),
                   by = .(subset, measure)]
    write_precise(d, file.path(out, paste0("trans_held_folds", suffix, ".tsv.gz")))
    write_precise(estimates, file.path(out, paste0("trans_held_summary", suffix, ".tsv")))
    estimates
}
historical <- collect(tables, "")
exact <- collect(tables_exact, "_ticks")
print(historical[measure %in% c("PC1","balanced_AoverB","rank_balanced_AoverB")])
all_correlations <- rbindlist(correlation)
summary <- all_correlations[, .(mean = mean(spearman), min = min(spearman), max = max(spearman)),
                            by = .(outcome, measure)]
print(summary[measure %in% c("PC1","balanced_AoverB")])
write_precise(all_correlations, file.path(out, "trans_correlation_folds.tsv.gz"))
write_precise(summary, file.path(out, "trans_correlations.tsv"))
cat("Saved all held-out trans and PC1 estimates in", out, "\n")
