# 34_regional/section_34e_region_contrasts.R
# Which marks distinguish retained compartments, and how large are their changes elsewhere?
# Unit  one biological library in a panel contrast, then one eligible 25 kb bin
# Inputs  34d unrounded regional profiles and 33a historical and exact PC1 decisions
# Outputs  34_regional/tables/multi25_{samples,contrasts,correlations}.tsv,
#          multi25_effects.rds, multi25_effects.tsv.gz and exact_boundary_effects.tsv
# Working directory  research/R. Rscript 34_regional/section_34e_region_contrasts.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
source("34_regional/regional_assays.R")
setDTthreads(1L)
out <- "34_regional/tables"
metadata <- fread(file.path(out, "multi25_metadata.tsv"), colClasses = c(batch = "character"))
profiles <- readRDS(file.path(out, "multi25.rds"))
ticks <- fread("33_compartments/tables/exact_signs.tsv.gz")
stopifnot(all(profiles$chrom == ticks$chrom), all(profiles$start == ticks$start))
bins <- profiles[clean == TRUE]
labels <- ticks[profiles$clean]
assays <- split(metadata, by = c("stage", "mark"), sorted = TRUE)

# 34e.1  Contrast the marked switches first in P12 H3K27ac -----------------
# The primary label is a mutant shift above 0.2 in adult Hi-C. The other
# comparison asks whether adult mutant PC1 itself is positive.
marked <- bins$both & bins$flip
ac <- metadata[stage == "P12" & mark == "ac"]
example <- regional_test(bins, ac, marked & bins$held, marked & !bins$held, "higher")
print(example$libraries)
print(example$summary)

# 34e.2  Repeat for both marks on the same bases and the negative controls
# Retain multiple testing within a comparison and across all five families.
compartment_tests <- function(early, adult, flip, held, in_A) {
    switched <- bins$both & flip
    windows <- list(higher = switched, still_A = switched, shared_mark = switched & bins$me3_shared_bp >= 500,
                    unmarked = bins$never & flip, stable_A = bins$both & early > 0 & adult > 0)
    results <- samples <- membership <- list()
    for (name in names(windows)) {
        case <- if (name == "still_A") in_A else held
        high <- windows[[name]] & case
        low <- windows[[name]] & !case
        selected <- lapply(assays, function(set) regional_test(bins, set, high, low, name))
        test <- rbindlist(lapply(selected, "[[", "summary"))
        test[, q_within_comparison := p.adjust(p, "BH")]
        results[[name]] <- test
        samples[[name]] <- rbindlist(lapply(selected, "[[", "libraries"))
        membership[[name]] <- ifelse(high, 1L, ifelse(low, -1L, 0L))
    }
    fitted <- rbindlist(results)
    fitted[, q_across_all := p.adjust(p, "BH")]
    list(effects = fitted, values = rbindlist(samples), membership = as.data.table(membership))
}
legacy <- compartment_tests(bins$P13_ctrl, bins$adult_ctrl, bins$flip, bins$held, bins$in_A)
correct <- compartment_tests(labels$early, labels$adult, labels$flip, labels$held, labels$in_A)
print(colSums(legacy$membership != correct$membership))
write_precise(legacy$effects, file.path(out, "multi25_contrasts.tsv"))
write_precise(legacy$values, file.path(out, "multi25_samples.tsv"))
write_precise(correct$values, file.path(out, "exact_boundary_samples.tsv"))
saveRDS(list(coordinates = bins[, .(chrom, start, end)], historical = legacy$membership, exact = correct$membership),
        file.path(out, "multi25_membership.rds"))
changed <- merge(legacy$effects, correct$effects, by = c("subset", "stage", "mark"), suffixes = c("_original", "_exact"))
changed[, c("difference", "sign_changed", "q_changed") :=
          .(contrast_exact - contrast_original, sign(contrast_exact) != sign(contrast_original),
            (q_across_all_exact < .05) != (q_across_all_original < .05))]
write_precise(changed, file.path(out, "exact_boundary_effects.tsv"))

# 34e.3  Retain a second table of per-bin effects --------------------------
# Signal is ranked within library across every clean bin, before excluding
# DNA-sparse bins. DNA is converted to percent. The total is the sum of the
# two typed marks, and the fraction is 5hmCG divided by that sum per pool.
response <- bins[, .(chrom, start, end, nref, ncg, P13_ctrl, adult_ctrl, P13_change, adult_change,
                     did, both, flip, held, in_A)]
for (samples in assays) {
    measure <- as.matrix(bins[, samples$track, with = FALSE])
    label <- paste(samples$stage[1], samples$mark[1], sep = "_")
    if (samples$mark[1] %in% dna_marks) {
        measure <- 100 * measure
        measure[bins$ncg < 10L, ] <- NA_real_
    } else measure <- column_ranks(measure)
    wt <- replicate_means(measure[, samples$condition == "ctrl", drop = FALSE])
    mutant <- replicate_means(measure[, samples$condition == "mut", drop = FALSE])
    response[, (paste0(label, c("_baseline", "_response"))) := list(wt, mutant - wt)]
}
saveRDS(response, file.path(out, "multi25_effects.rds"))
write_precise(response[marked], file.path(out, "multi25_effects.tsv.gz"))

# 34e.4  Do bins with stronger shifts also have larger measured effects?
# Restrict the correlation to marked controls that switched A to B.
fields <- grep("_(baseline|response)$", names(response), value = TRUE)
correlations <- rbindlist(lapply(fields, function(measurement) {
    y <- response[[measurement]]
    include <- which(marked & !is.na(y))
    rbindlist(lapply(c("P13_change", "adult_change", "did"), function(score) {
        data.table(measurement, score, n = length(include),
                   rho = cor(y[include], response[[score]][include], method = "spearman"))
    }))
}))
write_precise(correlations, file.path(out, "multi25_correlations.tsv"))
print(correlations[measurement %in% c("adult_total_response", "adult_fraction_response")])
cat("Saved full regional measurements and both PC1 assignment versions in", out, "\n")
