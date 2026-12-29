# 36_architecture/section_36i3_marked_switches.R
# Are H3K27me3-positive A-to-B transitions present in both healthy backgrounds?
# Unit  one marked 25 kb bin and one choice of withheld library per group
# Inputs  33a PC1 and exact signs, 33f library order, 36d3 independent profiles
# Outputs  36_architecture/tables/switch_{counts,folds,difference}.tsv and
#          *_exact.tsv, switch_eligibility.rds and switch_thresholds.tsv.gz
# Working directory  research/R. Rscript 36_architecture/section_36i3_marked_switches.R

suppressPackageStartupMessages(library(data.table))
source("33_compartments/held_libraries.R")
source("36_architecture/contrast_statistics.R")
source("36_architecture/megabases.R")
setDTthreads(1L)
out <- "36_architecture/tables"
raw <- readRDS("33_compartments/tables/pc1_bins.rds")
exact <- fread("33_compartments/tables/exact_signs.tsv.gz")
grid <- readRDS(file.path(out, "grid.rds"))
wide <- after_export(fread(file.path(out, "wide_profiles.tsv.gz")))
stopifnot(all(raw$chrom == exact$chrom & raw$start == exact$start & raw$end == exact$end))
raw[, `:=`(flip_exact = exact$flip, held_exact = exact$held, in_A_exact = exact$in_A)]

# 36i3.1  Mark declines in both references before selecting switches ------
# These regions use H3K27me3 at both control ages. A decline in just
# one external background remains in the heterogeneous comparison group.
marked <- raw[clean & both]
marked[, idx := megabase_index(chrom, start, grid)]
reference <- wide[match(marked$idx, index)]
marked[, `:=`(mature = reference$mature, hybrid = reference$h_age, valid = reference$valid)]
usable <- is.finite(marked$mature) & is.finite(marked$hybrid)
cat(sum(marked$flip), "full-cohort switches and", sum(marked$flip & usable), "with both reference values\n")
d <- marked[usable]
d[, down := mature < 0 & hybrid < 0]
count_switches <- function(flip, positive, higher) {
    rows <- list()
    for (mask in c("all","strict")) {
        eligible <- flip & (mask == "all" | d$valid)
        classes <- list(total = eligible, reference_down = eligible & d$down,
                      other = eligible & !d$down, reference_up = eligible & d$mature > 0 & d$hybrid > 0)
        for (selection in names(classes)) {
            i <- which(classes[[selection]])
            rows[[length(rows) + 1L]] <- data.table(mask, selection, bins = length(i),
                regions = uniqueN(d$idx[i]), retained = sum(positive[i]), higher = sum(higher[i]),
                mean_reference = mean(d$mature[i]), early = mean(d$P13_change[i]),
                adult = mean(d$adult_change[i]), interaction = mean(d$did[i]))
        }
    }
    rbindlist(rows)
}
original_counts <- count_switches(d$flip, d$in_A, d$held)
exact_counts <- count_switches(d$flip_exact, d$in_A_exact, d$held_exact)
print(exact_counts)

# 36i3.2  Select on two controls, test only in the withheld libraries ------
# Six-decimal rounding protects the selection step. The original "higher"
# indicator compared a single floating-point difference to 0.2. Evaluate
# it separately on its exact integer scale of thousandths.
pc1 <- as.matrix(d[, ..pc_fields])
draws <- chromosome_draws(d$chrom, 2000L, 6218L)
chromosome <- match(d$chrom, colnames(draws))
folds <- selection <- thresholds <- list()
boot <- matrix(0, nrow(draws), 7L)
for (j in seq_len(nrow(rotation_ids))) {
    held <- as.integer(rotation_ids[j])
    sample <- held_values(pc1, held)
    flip <- sample$fit[, "young_ctrl"] > 0 & sample$fit[, "adult_ctrl"] < 0
    selection[[j]] <- which(flip)
    observed <- sample$test
    early <- observed[, "young_mut"] - observed[, "young_ctrl"]
    adult <- observed[, "adult_mut"] - observed[, "adult_ctrl"]
    higher <- adult > .2
    exact_higher <- round(observed[, "adult_mut"] * 1000) - round(observed[, "adult_ctrl"] * 1000) > 200L
    changed <- which(flip & (higher != exact_higher))
    if (length(changed)) thresholds[[j]] <- cbind(fold = j, d[changed, .(chrom, start, idx, down)],
          control = observed[changed, "adult_ctrl"], mutant = observed[changed, "adult_mut"],
          historical = higher[changed], corrected = exact_higher[changed])
    y <- cbind(early, adult, interaction = adult - early, retained = observed[, "adult_mut"] > 0,
              higher, development = observed[, "adult_ctrl"] - observed[, "young_ctrl"], exact_higher)
    strata <- list(reference_down = flip & d$down, other = flip & !d$down)
    samples <- list()
    for (label in names(strata)) {
        rows <- which(strata[[label]])
        measures <- colMeans(y[rows, ])
        identifiers <- data.table(early_control = held[1L] - 1L, early_mutant = held[2L] - 1L,
                                  adult_control = held[3L] - 1L, adult_mutant = held[4L] - 1L)
        folds[[length(folds)+1L]] <- cbind(identifiers, selection = label, n = length(rows),
                                           as.data.table(as.list(measures)))
        index <- chromosome[rows]
        numerators <- matrix(0, ncol(draws), ncol(y))
        sums <- rowsum(y[rows, ], index, reorder = TRUE)
        numerators[as.integer(rownames(sums)), ] <- sums
        counts <- tabulate(index, ncol(draws))
        samples[[label]] <- (draws %*% numerators) / drop(draws %*% counts)
    }
    boot <- boot + samples$reference_down - samples$other
}
boot <- boot / nrow(rotation_ids)
colnames(boot) <- colnames(y)
full <- rbindlist(folds)
exceptions <- rbindlist(thresholds)
if (!nrow(exceptions)) exceptions <- data.table(fold = integer(), chrom = character(), start = integer(),
           idx = integer(), down = logical(), control = numeric(), mutant = numeric(),
           historical = logical(), corrected = logical())

# 36i3.3  Average over assignments on each common chromosome draw ---------
# These 81 assignments reuse 12 libraries. They describe selection
# sensitivity. Their dispersion is not a biological replication interval.
summarize_switch <- function(field) {
    a <- full[selection == "reference_down"][[field]]
    b <- full[selection == "other"][[field]]
    ci <- quantile(boot[, field], c(.025,.975), names = FALSE)
    data.table(quantity = field, down = mean(a), other = mean(b), difference = mean(a - b),
               min_fold = min(a - b), max_fold = max(a - b), chr_lo = ci[1L], chr_hi = ci[2L])
}
results <- rbindlist(lapply(colnames(y), summarize_switch))
print(results)
historical <- results[quantity != "exact_higher"]
corrected <- copy(historical)
corrected[quantity == "higher"] <- results[quantity == "exact_higher"]
corrected[quantity == "exact_higher", quantity := "higher"]
write_precise(original_counts, file.path(out, "switch_counts.tsv"))
write_precise(exact_counts, file.path(out, "switch_counts_exact.tsv"))
write_precise(full[, !"exact_higher"], file.path(out, "switch_folds.tsv"))
corrected_folds <- copy(full)
corrected_folds[, higher := exact_higher]
write_precise(corrected_folds[, !"exact_higher"], file.path(out, "switch_folds_exact.tsv"))
write_precise(historical, file.path(out, "switch_difference.tsv"))
write_precise(corrected, file.path(out, "switch_difference_exact.tsv"))
write_precise(exceptions, file.path(out, "switch_thresholds.tsv.gz"))
saveRDS(list(marked = marked, supported = which(usable), rotate = rotation_ids, eligible = selection,
             draws = draws), file.path(out, "switch_eligibility.rds"))
cat("Saved original and exact PC1 comparisons for", nrow(rotation_ids), "rotations in", out, "\n")
