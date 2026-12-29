# Rscript verification/contacts/check_66b1.R
# Test full-precision lambda fit against the laboratory table. Exact
# coordinates, decisions and ranks. Allow 1e-8 absolute plus 1e-8 relative
# for iterative dispersion estimates across R and numerical libraries and
# 1e-12 absolute for direct count ratios. Preserve every changed decision.
source("verification/contacts/compare.R")
folder <- "66_noncg/tables/lab"
em <- file.path(Sys.getenv("REPOS", "/data2/codex/repos"), "emseq-repo/results")
prior <- c(CH = file.path(em,"03_differential"), CA = file.path(em, "ca/03_differential"))
tests <- diagnostic <- list()
for (context in names(prior)) {
    x <- fread(file.path(folder, paste0(context, "_differential.tsv.gz")))
    y <- fread(file.path(prior[context], "mch_differential_results.tsv"))
    xmat <- fread(file.path(folder, paste0(context, "_sample_matrix.tsv.gz")))
    ymat <- fread(file.path(prior[context], "mch_sample_matrix.tsv"))
    tests[[paste(context,"ratios")]] <- check_columns(xmat, ymat, paste(context, "ratios"), tolerance = 1e-12)
    numeric_fit <- grep("^edger_|^p_bonferroni", names(y), value = TRUE)
    tests[[paste(context,"fit")]] <- check_columns(x,y,paste(context,"QL coefficients and tests"),
        "gene_id", numeric_fit, tolerance = 1e-8, relative = 1e-8)
    tests[[paste(context,"selection")]] <- check_columns(x,y,paste(context,"measurement order and calls"),
        fields = setdiff(names(y), numeric_fit), tolerance = 1e-12, exact = c("gene_length","start","end"))
    diagnostic[[context]] <- data.table(context, gene_id = x$gene_id, id_rank = seq_len(nrow(x)),
                  rank_lab = match(x$gene_id, y$gene_id))
    full <- merge(x, y, by = "gene_id", suffixes = c("", "_lab"))
    print(full[, .(n = .N, beta = max(abs(edger_logFC - edger_logFC_lab)), F = max(abs(edger_F - edger_F_lab)),
                   q = max(abs(edger_fdr - edger_fdr_lab)), p = max(abs(edger_pval - edger_pval_lab)),
                   changed_q = sum(sig_fdr005 != sig_fdr005_lab), changed_sign = sum(sign(edger_logFC) != sign(edger_logFC_lab)))])
    stopifnot(all(sign(full$edger_logFC) == sign(full$edger_logFC_lab)))
    # All entries in the QQ table follow the sorted tests, BCV uses BED order.
    qq <- fread(file.path(folder, paste0(context, "_qq.tsv.gz")))
    bc <- fread(file.path(folder, paste0(context, "_bcv.tsv.gz")))
    stopifnot(identical(qq$gene_id, x$gene_id), identical(bc$gene_id, xmat$gene_id),
              max(abs(qq$observed + log10(x$edger_pval))) <= 1e-10)
    header <- readLines(file.path("../investigations/noncg/records/legacy", paste0(context,"_summary.txt.source")))
    stats <- fread(file.path(folder, "model_summary.tsv"))
    selected <- which(stats$context == context)
    stats <- stats[selected]
    printed <- c(sprintf("Testable genes: %d", stats$tested), sprintf("  FDR < 0.05: %d", stats$n_q05),
        sprintf("  FDR < 0.10: %d", stats$n_q10), sprintf("  Bonferroni < 0.05: %d", stats$n_bonferroni),
        sprintf("  Common dispersion: %.6f (BCV: %.4f)", stats$common, sqrt(stats$common)),
        sprintf("  lambda_GC: %.3f", stats$lambda_GC))
    stopifnot(all(trimws(printed) %in% trimws(header)))
}
write_precise(rbindlist(diagnostic), "verification/contacts/66b1_ranks.tsv.gz")
write_comparisons(tests, "66b1.tsv")
