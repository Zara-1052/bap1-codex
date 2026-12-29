# 38_gene_contacts/section_38m3_mirror_correlations.R
# Do equally distant CpGs agree more with a gain peak in their own gene?
# Unit  one disjoint gene pair, comparing adult responses across batches
# Inputs  38m2 directly recounted sites, 38l1 arms, 10 RNA reference and fit
# Outputs  tables/mirror_covariates.tsv, mirror_test.tsv and mirror_models.rds
# Working directory  research/R. Rscript 38_gene_contacts/section_38m3_mirror_correlations.R

source("38_gene_contacts/review_changes.R")
out <- gene_table_dir
d <- readRDS(file.path(out, "direct_mirror.rds"))
arms <- readRDS(file.path(out, "direct_regions.rds"))
rna <- "10_rna/tables"
v10 <- fread(file.path(rna, "salmon_adult_adjusted_genes.tsv"))
samples <- fread(file.path(rna, "public_rnaseq_biology.tsv"))
expression <- fread(file.path(rna, "salmon_all_gene_tpm.tsv"))
positions <- c("anchor", "same", "neighbor")
age0 <- 8L
rna_keys <- c("tpm_focal", "tpm_other")
core_keys <- c(rna_keys, "size_focal", "size_other", "n_anchor", "n_pairs", "mean_radius",
    unlist(lapply(positions, function(side) paste0(side, "_", c("P12_T", "P12_H", "tss_bp", "atac")))))

# 38m.6  Inspect the gene assignments separately from the DNA readouts -------
# First test the stable ID and compatible locus, then reserve a separate
# filter for matches that did not change transcript annotation version.
stopifnot(!anyDuplicated(v10$gene_id_unversioned), !anyDuplicated(expression$gene_id))
controls <- samples[stage == "adult" & condition == "ctrl", accession]
mean_tpm <- rowMeans(expression[, ..controls])
d[, both_measured := other %in% arms[test == "all", gene]]
for (side in c("focal", "other")) {
    start <- d[[paste0(side, "_start")]]
    end <- d[[paste0(side, "_end")]]
    ensembl <- sub("\\..*$", "", d[[paste0(side, "_gene_id")]])
    candidate <- v10[match(ensembl, gene_id_unversioned)]
    overlap <- pmin(candidate$end, end) - pmax(candidate$start, start)
    use <- !is.na(candidate$gene_id) & candidate$chrom == d$chrom & candidate$biotype == "protein_coding" &
           candidate$strand == d[[paste0(side, "_strand")]] &
           overlap >= .8 * pmax(end - start, candidate$end - candidate$start)
    matched <- ifelse(use, candidate$gene_id, NA_character_)
    tpm <- log2(1 + mean_tpm[match(matched, expression$gene_id)])
    earlier <- d[[paste0(side, "_log2tpm")]]
    stopifnot(max(abs(earlier - tpm), na.rm = TRUE) < 1e-10)
    set(d, j = paste0("size_", side), value = end - start)
    set(d, j = paste0("v10_", side), value = matched)
    set(d, j = paste0("tpm_", side), value = tpm)
    set(d, j = paste0("lfc_", side), value = ifelse(use & candidate$in_model, candidate$log2FoldChange, NA_real_))
    cat(side, "genes with a compatible vM10 locus", sum(use), "of", nrow(d), "\n")
}

# 38m.7  Build the response and the separate baseline covariates -------------
# The young measures use four control P12 pools. When estimating an adult
# sex-specific contrast, adjust for adult control DNA in the opposite sex.
changes <- list()
for (side in positions) {
    prefix <- paste0(side, "_")
    for (mark in c("T", "H")) {
        x <- as.matrix(d[, paste0(prefix, mark, 0:15), with = FALSE])
        set(d, j = paste0(prefix, "P12_", mark), value = pool_mean(x[, 1:4]))
        set(d, j = paste0(prefix, "Fctrl_", mark), value = pool_mean(x[, 9:10]))
        set(d, j = paste0(prefix, "Mctrl_", mark), value = pool_mean(x[, 11:12]))
    }
    changes[[side]] <- chemical_changes(paired_fields(d, prefix, age0))
}
typed <- Reduce("&", lapply(changes, function(y) complete_values(y$F)))
d[, all_defined := typed]
d[, close_RNA := !is.na(tpm_focal) & !is.na(tpm_other) & abs(tpm_focal - tpm_other) <= 2]
d[, strict := is.finite(focal_log2tpm) & is.finite(other_log2tpm)]
d[, RNA_ok := is.finite(tpm_focal) & is.finite(tpm_other)]
d[, both_lfc := is.finite(lfc_focal) & is.finite(lfc_other)]
d[, n25 := n_pairs >= 25L & n_anchor >= 25L]
variables <- c("chrom", "peak", "focal_gene_id", "other_gene_id", "v10_focal", "v10_other", "lfc_focal", "lfc_other",
    "both_measured", "RNA_ok", "strict", "close_RNA", "both_lfc", "n25", "all_defined", "max_error", "mean_error",
    core_keys)
print(d[all_defined == TRUE, .(present = .N, close = sum(close_RNA), exact = sum(strict),
    matched = sum(RNA_ok), measured = sum(both_measured), both = sum(both_lfc), at_least_25 = sum(n25))])
write_precise(d[, ..variables], file.path(out, "mirror_covariates.tsv"))

# 38m.8  Partial rank correlation of the two opposing comparisons ------------
# Center tied ranks and remove their linear projections onto the same
# ranked covariates. Each chromosome omission recomputes ranks and fits.
rank_association <- function(values) {
    ranked <- apply(values, 2, rank, ties.method = "average")
    ranked <- sweep(ranked, 2, colMeans(ranked), "-")
    y <- ranked[, 1:3]
    if (ncol(ranked) > 3L) {
        nuisance <- ranked[, -(1:3), drop = FALSE]
        y <- lm.fit(nuisance, y)$residuals
    }
    r <- cor(y)[1, 2:3]
    c(same = unname(r[1]), neighbor = unname(r[2]), gap = unname(r[1] - r[2]))
}
fit_comparison <- function(focal, same, other, mask, adjustment, details, table) {
    input <- cbind(focal = focal, same = same, other = other)
    if (length(adjustment)) input <- cbind(input, as.matrix(table[, ..adjustment]))
    keep <- input[mask, , drop = FALSE]
    stopifnot(all(is.finite(keep)))
    chromosome <- table$chrom[mask]
    observed <- rank_association(keep)
    omitted <- vapply(autosomes, function(ch) rank_association(keep[chromosome != ch, ]), numeric(3))
    summary <- apply(cbind(observed, omitted), 1, genomic_interval)
    result <- data.table(n = sum(mask), same = observed[1], neighbor = observed[2], gap = observed[3],
        genome_lo = summary[2, 3], genome_hi = summary[3, 3], same_lo = summary[2, 1], same_hi = summary[3, 1],
        neighbor_lo = summary[2, 2], neighbor_hi = summary[3, 2])
    list(estimate = cbind(details, result), peak = table$peak[mask], fields = adjustment, omissions = omitted)
}

# Start with the 5hmCG share at the peak in batch 1. Compare it to each
# partner in batch 2. Exchange the assignments in the full analysis below.
first <- pool_mean(changes$anchor$F[, c(1, 3)])
second <- pool_mean(changes$same$F[, c(2, 4)])
external <- pool_mean(changes$neighbor$F[, c(2, 4)])
example <- fit_comparison(first, second, external, typed, character(),
    data.table(metric = "F", split = "B1_B2", model = "valid"), d)
print(example$estimate)

# 38m.9  Repeat the comparison with different populations and adjustments ---
# A restriction on similar expression or RNA model availability changes
# which gene pairs enter. Adjustment alone preserves the underlying subset.
control <- typed & d$RNA_ok
with_change <- control & d$both_lfc
masks <- list(valid = typed, n25 = typed & d$n25, both_measured = typed & d$both_measured,
              control_RNA = control, control_RNA_partial = control, all_controls_partial = control,
              strict_versions = control & d$strict, close_expression = control & d$close_RNA,
              close_expression_partial = control & d$close_RNA, both_RNA_changes = with_change,
              RNA_change_partial = with_change)
adjustments <- list(control_RNA_partial = rna_keys, all_controls_partial = core_keys, strict_versions = core_keys,
    close_expression_partial = core_keys, RNA_change_partial = c(core_keys, "lfc_focal", "lfc_other"))
models <- list()
batch1 <- c(1, 3)
batch2 <- c(2, 4)
for (mark in c("F", "H", "T", "M")) {
    for (split in c("B1_B2", "B2_B1")) {
        i <- if (split == "B1_B2") batch1 else batch2
        j <- if (split == "B1_B2") batch2 else batch1
        x <- changes$anchor[[mark]][, i]
        y <- changes$same[[mark]][, j]
        z <- changes$neighbor[[mark]][, j]
        for (model in names(masks)) {
            labels <- data.table(metric = mark, split = split, model = model)
            models[[paste(mark, split, model)]] <- fit_comparison(pool_mean(x), pool_mean(y), pool_mean(z),
                masks[[model]], adjustments[[model]], labels, d)
        }
        for (sex in 1:2) {
            outside <- c("Mctrl", "Fctrl")[sex]
            extra <- unlist(lapply(positions, function(site) paste(site, outside, c("H", "T"), sep = "_")))
            alternatives <- list(before = core_keys, condition = c(core_keys, extra))
            for (version in names(alternatives)) {
                model <- paste(version, outside, sep = "_")
                labels <- data.table(metric = mark, split = split, model = model)
                models[[paste(mark, split, model)]] <- fit_comparison(x[, sex], y[, sex], z[, sex],
                    control, alternatives[[version]], labels, d)
            }
        }
    }
}
for (model in c("RNA", "RNA_partial")) {
    labels <- data.table(metric = "F", split = "anchor_vs_RNA", model = model)
    covariates <- if (model == "RNA") character() else core_keys
    models[[model]] <- fit_comparison(pool_mean(changes$anchor$F), d$lfc_focal, d$lfc_other,
                                     with_change, covariates, labels, d)
}
results <- rbindlist(lapply(models, "[[", "estimate"))
print(results[metric == "F" & model %in% c("valid", "all_controls_partial", "close_expression", "RNA_change_partial")])
write_precise(results, file.path(out, "mirror_test.tsv"))
saveRDS(list(models = models, data = d, changes = changes), file.path(out, "mirror_models.rds"))
cat("Saved", nrow(results), "mirror comparisons with covariates, omissions and memberships in", out, "\n")
