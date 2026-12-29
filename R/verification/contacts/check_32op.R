# Rscript verification/contacts/check_32op.R
# Compare full keys, classifications and every archived summary. The
# discovery tables were printed at 10 digits. Use their half-last-digit
# bound and 1e-12 absolute for aggregated arithmetic. The later review
# wrote full precision, allowing only 1e-12 absolute error.
source("verification/contacts/compare.R")
source("32_promoters/abc_pairs.R")
out <- "32_promoters/tables/abc"
old <- "../investigations/contacts/results"
review <- "../reviews/audit_contacts/abc_checks"
products <- "/data2/codex/repos/mariner_hi-c/abc/results"
checks <- list()
keys <- list(abc_denominators.tsv = c("cohort", "subset"),
             abc_recovery.tsv = c("cohort","restored"), abc_restored_pairs.tsv.gz = pair_key,
             abc_components.tsv = c("model","subset"), abc_gene_scores.tsv.gz = c("model","TargetGene"),
             abc_threshold_rounding.tsv = pair_key, abc_possible_imputations.tsv.gz = pair_key,
             abc_threshold_transition.tsv = c("population","gate","source_class"))
for (file in names(keys)) {
    x <- fread(file.path(out, file))
    y <- fread(file.path(old, file))
    exact <- c("start", "end", "distance", "index_row", "n", "gain", "loss", "other", "genes", "pairs", "n_genes", "n_pairs",
               "all_pairs", "all_genes", "reversed_normalized", "reversed_product", "at_or_below_0.01_after_recovery",
               "opposite_and_above_0.01_after_recovery")
    checks[[file]] <- check_columns(x, y, file, keys = keys[[file]], exact = exact, tolerance = 1e-12, relative = 5e-10)
}
for (file in c("abc_files.tsv", "abc_validation_files.tsv")) {
    sources <- fread(file.path(old, file))
    sources[, observed := vapply(path, function(p) digest::digest(file = p, algo = "sha256"), "")]
    fwrite(sources, file.path("verification/contacts", paste0("32o_", file)), sep = "\t")
    stopifnot(all(sources$sha256 == sources$observed))
}

# The original external Step 15 summarized the first six correlations
# from its own six-decimal exchange. Retain the original 1e-6 check.
summary <- fread("../investigations/contacts/source/abc_step15_original.tsv")
observed <- fread(file.path(out, "abc_components.tsv"))[model == "source"]
actual <- as.vector(t(as.matrix(observed[, .(dAC, dA, dC)])))
checks$step15 <- check_columns(data.table(value = actual), data.table(value = summary$spearman_rho[1:6]),
                                 "Step 15 components", tolerance = 1e-6)
initial <- as.data.table(tsv_decimal(file.path(products, "delta_abc_all_pairs.tsv")))
changes <- as.data.table(tsv_decimal(file.path(old, "abc_restored_pairs.tsv.gz")))
test <- restore_abc_pairs(initial, changes)
written <- as.data.table(tsv_decimal(file.path(out, "abc_restored_all.tsv.gz")))
checks$utility <- check_columns(written, test, "roundtrip repaired fields", keys = pair_key,
                               exact = names(test))
subsample <- sort(c(1:1000, which(initial$hic_contact_pl_scaled_adj_KO == 0)[1:50]))
subsample <- unique(subsample)
partial <- restore_abc_pairs(initial[subsample], changes)
checks$subset <- check_columns(partial, test[subsample], "coordinate-restricted utility", keys = pair_key)

# Exact gene totals and transitions at the subsequent review's own precision.
review_keys <- list(rna.tsv = c("input","panel","predictor"), activity.tsv = c("input", "subset","predictor"),
                    genes.tsv.gz = "TargetGene", elements.tsv.gz = c("chr","start","end"))
for (file in names(review_keys)) {
    x <- fread(file.path(out, file))
    y <- fread(file.path(review, file))
    checks[[file]] <- check_columns(x, y, file, keys = review_keys[[file]], tolerance = 1e-12,
                             exact = c("start","end","n","n_genes","peak","peaks","ties","agree"))
}
first <- fread(file.path(out, "top_changes.tsv.gz"))
prior <- fread(file.path(products, "gene_level_summary.tsv"))
staged <- first[, .(TargetGene, max_delta_abc = delta_ABC_source, max_delta_unnorm = delta_unnorm_source,
                    top_enh_start = start_source, top_enh_end = end_source, dysregulated = joint_source)]
checks$step7 <- check_columns(staged, prior, "original Step 7", keys = "TargetGene",
                               fields = names(staged), tolerance = 1e-7, exact = c("top_enh_start","top_enh_end"))
staged <- readRDS(file.path(out, "element_versions.rds"))$staged
prior <- fread(file.path(products, "k119ub_abc_enhancer_merged.tsv"))
checks$step10 <- check_columns(staged, prior, "original Step 10", keys = c("chr","start","end"),
          fields = c("delta_activity","mean_delta_abc","mean_delta_unnorm","Fold","n_genes"), tolerance = 1e-10)
changes <- fread(file.path(out, "abc_sign_changes.tsv"))
log <- readLines("../investigations/contacts/logs/abc_recovery-initial.log")
for (field in c("dABC","dAC","dA","dC")) {
    n <- changes[measure == field, sum(reversed)]
    stopifnot(any(log == paste("genes changing summed direction after reinstatement", field, n)))
}
qc <- fread(file.path(out, "imputation_counts.tsv"))
log <- readLines("../investigations/contacts/logs/abc_validation-initial.log")
for (i in 1:2) {
    stopifnot(any(log == paste(qc$genotype[i], "matches all self promoters", qc$matching_self[i],
                                 "and all saved contacts", qc$matching_all[i], "pairs", qc$pairs[i])))
}
write_comparisons(checks, "32op.tsv")
