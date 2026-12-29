# 38_gene_contacts/section_38j4_assay_contrasts.R
# Does another chemistry recover the local excess change in total CG?
# Unit  per-site adult mutant minus control, then a high-minus-low contrast
# Input  38j3 common sites and the corresponding frozen P20 and P21 tail labels
# Outputs  tables/chemistry_check.tsv, chemistry_membership.rds and chemistry_pools.tsv
# Working directory  research/R. Rscript 38_gene_contacts/section_38j4_assay_contrasts.R
#
# EM and WGBS combine methylation and hydroxymethylation. Agreement supports
# a change in total modified CG, without resolving the chemical composition.

source("38_gene_contacts/chemistry.R")
out <- gene_table_dir
sites <- readRDS(file.path(out, "chemistry_sites.rds"))
sites[, row := .I]
pairs <- c("F1", "F2", "M1", "M2")
em_names <- paste0(rep(c("ctrl_", "mut_"), each = 4L), rep(pairs, 2))
pilot_names <- c("W_ctrl_3139", "W_ctrl_3200", "W_mut_3391", "W_mut_3201")
minimum_depths <- c(1L, 3L)
results <- selections <- list()

# 38j.8  Start with one random-background CpG -------------------------------
# The independently sampled background and the developmental tails are
# reported separately. Both strands of every EM library need enough reads.
deep <- sites[EM == TRUE]
em <- strand_measurements(deep, em_names)
all_depth <- apply(em$n, 1L, min)
example <- which(deep$background & all_depth >= 1 & deep$ac20_tail != 0)[1]
print(deep[example, .(chrom, pos, gene, ac20_q, ac20_tail, T8, T12)])
print(data.table(library = em_names, forward = em$n[example, , "p"], reverse = em$n[example, , "m"],
    pct_forward = 100 * em$m[example, , "p"] / em$n[example, , "p"],
    pct_reverse = 100 * em$m[example, , "m"] / em$n[example, , "m"]))

# 38j.9  Compare the same pools at exactly the same sites -------------------
# The primary EM estimate gives the two strands equal weight. Pooling their
# counts instead gives the deeper strand greater influence. Neither weights
# sites by depth in the subsequent comparison across genes.
for (panel in c("random", "developmental")) for (dep in minimum_depths) {
    use <- all_depth >= dep & (if (panel == "random") deep$background else deep$tail)
    m <- em$m[use, , ]
    n <- em$n[use, , ]
    per_strand <- 100 * m / n
    balanced <- (per_strand[, , "p"] + per_strand[, , "m"]) / 2
    pooled <- 100 * (m[, , "p"] + m[, , "m"]) / (n[, , "p"] + n[, , "m"])
    change <- balanced[, 5:8] - balanced[, 1:4]
    alternative <- pooled[, 5:8] - pooled[, 1:4]
    matched <- evoc_total(deep[use])
    measures <- list(EM = change, evoC = matched, EM_minus_evoC = change - matched, EM_by_depth = alternative)
    values <- list()
    for (label in names(measures)) {
        y <- measures[[label]]
        for (j in seq_along(pairs)) values[[paste(label, pairs[j], sep = "_")]] <- y[, j]
        values[[label]] <- rowMeans(y)
        values[[paste0(label, "_female")]] <- rowMeans(y[, 1:2])
        values[[paste0(label, "_male")]] <- rowMeans(y[, 3:4])
    }
    labels <- data.table(assay = "EM", panel = panel, minimum = dep, samples = "all")
    key <- paste("EM", panel, dep)
    tab <- chemical_comparisons(deep[use], as.data.table(values), labels)
    results[[key]] <- tab$rows
    selections[[key]] <- tab$selections
    cat(key, sum(use), "sites reaching this depth on both strands of every pool\n")
}

# 38j.10  The four male pilot animals cover fewer of the measured sites -----
# The two matched pairs each overlap one adult male evoC control and mutant
# pool. The cross-pair comparisons and female evoC give different donor
# checks. Keep all-four coverage separate, even when too little remains.
pilot <- sites[pilot == TRUE]
wg <- strand_measurements(pilot, pilot_names)
pair_ids <- list(matched_1 = c(1, 3), matched_2 = c(2, 4), cross_1 = c(1, 4),
                 cross_2 = c(2, 3), all_four = 1:4)
for (pair in names(pair_ids)) for (kind in c("dyad", "same_strand")) {
    ids <- pair_ids[[pair]]
    mod <- wg$m[, ids, ]
    depth <- wg$n[, ids, ]
    total <- depth[, , "p"] + depth[, , "m"]
    if (kind == "dyad") {
        use <- rowSums(total > 0) == length(ids)
        obs <- 100 * (mod[use, , "p"] + mod[use, , "m"]) / total[use, ]
    } else {
        # A strand is usable only if measured in every selected animal.
        plus <- rowSums(depth[, , "p"] > 0) == length(ids)
        minus <- rowSums(depth[, , "m"] > 0) == length(ids)
        use <- plus | minus
        pct <- 100 * mod[use, , ] / pmax(1, depth[use, , ])
        obs <- (pct[, , "p"] * plus[use] + pct[, , "m"] * minus[use]) / (plus[use] + minus[use])
    }
    first <- seq_len(length(ids) / 2L)
    change <- obs[, first + length(first), drop = FALSE] - obs[, first, drop = FALSE]
    paired <- evoc_total(pilot[use])
    values <- data.table(WGBS = rowMeans(change), evoC = rowMeans(paired),
        evoC_female = rowMeans(paired[, 1:2]), evoC_male = rowMeans(paired[, 3:4]))
    values[, WGBS_minus_evoC := WGBS - evoC]
    if (pair == "all_four") {
        values[, WGBS_pair_1 := change[, 1]]
        values[, WGBS_pair_2 := change[, 2]]
    }
    if (startsWith(pair, "matched")) values[, evoC_shared_male_pool := paired[, ids[1] + 2L]]
    labels <- data.table(assay = "WGBS", panel = kind, minimum = 1L, samples = pair)
    key <- paste("WGBS", kind, pair)
    tab <- chemical_comparisons(pilot[use], values, labels)
    results[[key]] <- tab$rows
    selections[[key]] <- tab$selections
    cat(key, sum(use), "sites measured in every required animal\n")
}
estimates <- rbindlist(results, fill = TRUE, use.names = TRUE)
saveRDS(selections, file.path(out, "chemistry_membership.rds"))
write_precise(estimates, file.path(out, "chemistry_check.tsv"))
print(estimates[group == "top" & ranking == "ac20" & weight == "paired_genes" &
    minimum == 1L & measure %in% c("EM", "evoC", "WGBS", "EM_minus_evoC", "insufficient")])
cat(sum(estimates$measure == "insufficient"), "groups failed the prespecified support requirements\n")

# 38j.11  Contrast genomic variation with the four paired pool changes -------
# Only EM has a complete four-stratum chemical comparison on the same
# biological pools. The nominal t interval has three residual degrees.
pooled <- estimates[assay == "EM"]
ids <- c("panel", "minimum", "ranking", "weight", "group")
summaries <- list()
for (method in c("EM", "evoC", "EM_minus_evoC", "EM_by_depth")) {
    labels <- paste(method, pairs, sep = "_")
    one <- pooled[measure %in% labels, .(gap = gap[match(labels, measure)], pair = pairs), by = ids]
    matrix <- dcast(one, panel + minimum + ranking + weight + group ~ pair, value.var = "gap")
    x <- as.matrix(matrix[, ..pairs])
    radius <- qt(.975, 3L) * apply(x, 1L, sd) / 2
    matrix[, assay := method]
    matrix[, mean := rowMeans(x)]
    matrix[, lo := mean - radius]
    matrix[, hi := mean + radius]
    direct <- pooled[measure == method][matrix, on = ids, gap]
    stopifnot(max(abs(direct - matrix$mean)) < 1e-9)
    summaries[[method]] <- matrix
}
summary <- rbindlist(summaries)
setcolorder(summary, c(ids, "assay", "mean", "lo", "hi", pairs))
print(summary[panel == "random" & minimum == 1L & weight == "paired_genes" & ranking == "ac20"])
write_precise(summary, file.path(out, "chemistry_pools.tsv"))
cat("Saved site memberships, genomic intervals and matched-pool estimates in", out, "\n")
