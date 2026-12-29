# 36_architecture/section_36h5_reselect.R
# Do the conclusions transfer when another normal cohort chooses the pairs?
# Unit  one same-chromosome pair selected in a specified healthy background
# Inputs  36g1 assays and alternative normal profiles, 36h1 midpoint selection
# Outputs  36_architecture/tables/{reselected_pairs.tsv,reselected.tsv,
#          donor_matches.rds}
# Working directory  research/R. Rscript 36_architecture/section_36h5_reselect.R

suppressPackageStartupMessages(library(data.table))
source("36_architecture/regional_features.R")
source("36_architecture/matching.R")
setDTthreads(1L)
out <- "36_architecture/tables"
features <- readRDS(file.path(out, "regional_features.rds"))
selection <- readRDS(file.path(out, "window_matches.rds"))
d <- features$regions[selection$rows]
original <- selection$matches$mid$pairs
original_arms <- c(original$gain_idx, original$loss_idx)
references <- list(B6 = c("B14","B56"), F1 = c("F14","F56"),
                   L = c("B14L","B56L"), H = c("B14H","B56H"))
assays <- c("hmc","mc","fraction","total","ub","ac","me3","pc","transAB","raw_color","u10_near","u10_trans")

# 36h5.1  Vary only the two profiles used for assignment ------------------
# The sex proxies split the reference by X:A ratio. These are two
# subsets of the same B6 samples. The F1 nuclei have another background.
# The laboratory measurements remain fixed throughout.
assignments <- tests <- selections <- list()
for (source in names(references)) {
    chosen <- copy(d)
    labels <- paste0("raw_", references[[source]])
    chosen[, `:=`(raw_B14 = d[[labels[1]]], raw_B56 = d[[labels[2]]])]
    selections[[source]] <- match_changes(chosen, "mid")
    selected <- selections[[source]]$pairs
    if (source == "B6") stopifnot(identical(selected$gain_idx, original$gain_idx),
                                   identical(selected$loss_idx, original$loss_idx))
    selected[, fresh := !gain_idx %in% original_arms & !loss_idx %in% original_arms]
    assignments[[source]] <- selected[, .(reference = source, gain_idx, loss_idx, fresh)]
    cat(source, nrow(selected), "pairs of which", sum(selected$fresh), "avoid both original arms\n")

    # 36h5.2  Exclude any original arm in a separate comparison -----------
    # A new pairing can reuse a location on either side. Remove both-arm
    # overlaps before computing changes on the disjoint subset.
    for (subset in c("full","disjoint")) {
        pairs <- if (subset == "full") selected else selected[fresh == TRUE]
        if (!nrow(pairs)) next
        for (assay in assays) {
            groups <- all_groups(features, assay)
            differences <- lapply(groups, function(values) {
                v <- values[selection$rows, ]
                v[pairs$gain, ] - v[pairs$loss, ]
            })
            sample <- lapply(differences, colMeans)
            estimate <- library_intervals(sample)
            means <- group_means(differences)
            estimates <- means %*% t(four_groups)
            setnames(estimate, "contrast", "test")
            estimate[, test := early_label(test)]
            tests[[length(tests) + 1L]] <- cbind(reference = source, subset = subset, pairs = nrow(pairs),
                                    assay = assay, estimate, pos = colSums(estimates > 0))
        }
    }
}
summary <- rbindlist(tests)
print(summary[assay %in% c("pc","hmc","mc") & test == "interaction",
              .(reference, subset, pairs, assay, estimate, lo, hi)])
write_precise(rbindlist(assignments), file.path(out, "reselected_pairs.tsv"))
write_precise(summary, file.path(out, "reselected.tsv"))
saveRDS(selections, file.path(out, "donor_matches.rds"))
cat("Saved all cohort-specific assignments and estimates in", out, "\n")
