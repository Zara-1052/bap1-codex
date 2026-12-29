# From research/R run   Rscript verification/rna/check_10e.R
source("verification/rna/check_table.R")
sheets <- c("candidate_gene_list", "adult_te_genes","adult_te_candidates","adult_te_size_factors",
            "adult_te_age_sex_adjusted_genes","adult_te_age_sex_adjusted_candidates")
out <- "10_rna/tables"
checks <- do.call(rbind, lapply(sheets, function(name) {
  file <- paste0(name, ".tsv")
  compare_sheet(file.path(out, file), file.path("../investigations/rna/tables", file),
                name, exact = c("start","end"), atol = 1e-9, rtol = 1e-10)
}))
# Independently fitted unadjusted statistics versus the historical lab release.
# Match all genes AND repeat features by the original feature ID.
lab <- read.csv("/data2/rs_256/rnaseq/mouse/TE_analysis/260530_results/TE_DESeq2_results.csv")
refit <- read.delim(file.path(out, "adult_te_refit_all_features.tsv"))
fit_comparison <- compare_sheet(refit, lab, "all_feature_refit_vs_lab",
                                key = "feature", atol = 1e-7, rtol = 1e-10)
print(fit_comparison)
lab <- lab[match(refit$feature, lab$feature), ]
stopifnot(identical(lab$feature, refit$feature))
d <- data.frame(feature = refit$feature,
                d_logFC = refit$log2FoldChange - lab$log2FoldChange,
                d_q = refit$padj - lab$padj,
                changed_sign = sign(refit$log2FoldChange) != sign(lab$log2FoldChange),
                changed_call = (refit$padj < .05) != (lab$padj < .05),
                changed_fold = (abs(refit$log2FoldChange) > log2(1.5)) !=
                               (abs(lab$log2FoldChange) > log2(1.5)))
write.table(d, "verification/rna/10e_refit_differences.tsv", sep = "\t", row.names = FALSE, quote = FALSE)
print(colSums(d[c("changed_sign","changed_call","changed_fold")], na.rm = TRUE))
stopifnot(!any(d$changed_fold, na.rm = TRUE))
write_checks(rbind(checks, fit_comparison), "verification/rna/10e.tsv")
