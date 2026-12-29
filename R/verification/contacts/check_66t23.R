# Rscript verification/contacts/check_66t23.R
# Original lab tables contain rounded decimals. Require exact class and
# nearest membership, rounded signals, three-figure FDR and counts. Allow
# 1e-12 absolute plus 1e-11 relative for 15-digit continuous estimates.
source("verification/contacts/compare.R")
out <- "66_noncg/tables/legacy86"
lab <- file.path(Sys.getenv("REPOS","/data2/codex/repos"),
      "mariner_hi-c/biomodal/downstream/plots/visualizations/tables")
read <- function(folder,filename) as.data.table(read.delim(file.path(folder,filename),check.names = FALSE))
checks <- list()
files <- c(selected_gene_matrix.tsv.gz = "mecp2_gene_level_correlation.tsv",
           all_genes.tsv.gz = "65_methylation_mecp2_gene_overlap.tsv",
           eligible_CH.tsv.gz = "65_mecp2_bound_no_methylation_genes.tsv",
           cohorts.tsv = "65_methylation_mecp2_cascade.tsv",dependence.tsv = "65_fisher_context_dependence.tsv",
           marks.tsv.gz = "diffbind_gene_level_all_marks.tsv")
for (file in names(files)) {
    x <- read(out,file)
    y <- read(lab,files[file])
    keys <- if ("gene" %in% names(y)) "gene" else if ("test" %in% names(y)) "test" else "category"
    exact <- c("start","end","n","mecp2_n_peaks","mecp2_peak_start","mecp2_peak_end",
       "atac_n_peaks","k27ac_n_peaks","k27me3_n_peaks","k119ub_n_peaks","n_genes_tested","both_sig","mc_only",
       "mecp2_only","neither","mc_sig","hmc_sig")
    if (file == "eligible_CH.tsv.gz") exact <- names(y)
    checks[[file]] <- check_columns(x,y,file,keys,tolerance = 1e-12,relative = 1e-11,exact = exact)
}
write_comparisons(checks,"66t23.tsv")
