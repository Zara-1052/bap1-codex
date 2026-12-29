# Rscript verification/contacts/check_32kl.R
# The original sample, model and chromosome identities are exact. Allow
# 1e-9 absolute plus 5e-10 relative for loss reduction, ridge fits, rank
# coefficients and historical 10-digit text. Tree predictions are from
# the same estimator release. Check each prediction, not only Q².
source("verification/contacts/compare.R")
out <- "32_promoters/tables/models"
ref <- "../investigations/contacts/results"
parts <- c("model","improvement","chromosomes","associations","predictions","coefficients")
files <- list.files(ref, pattern = paste0("^(", paste(parts, collapse = "|"), ")_main_.*[.]tsv([.]gz)?$"))
files <- c("primary_gene_predictors.tsv.gz", files, list.files(ref, "^sensitivity_(ranks_|betas_)?(general|ice)_"))
if (Sys.getenv("HIC_ONLY_MAIN", "") == "yes") files <- files[!startsWith(files, "sensitivity_")]
checks <- list()
for (file in files) {
    x <- fread(file.path(out, file))
    y <- fread(file.path(ref, file))
    key <- if (startsWith(file, "sensitivity_betas_")) c("model","spec","held_out","predictor") else
        if (startsWith(file, "sensitivity_ranks_")) c("spec","metric") else
        if (startsWith(file, "sensitivity_")) c("spec","model1","model2") else
        switch(sub("_.*", "", file), model = "model", improvement = c("model1","model2"),
               chromosomes = c("model1","model2","chrom"), associations = "predictor",
               predictions = "name", coefficients = c("model","held_out","predictor"), primary = "name")
    for (table in list(x, y)) {
        if ("delta_q2" %in% names(table)) table[, direction := sign(delta_q2)]
        if ("p025" %in% names(table)) table[, c("low","high") := .(sign(p025), sign(p975))]
    }
    exact <- c("n", "n_chrom", "n_genes", "chrom_better", "chrom_total", "n_testable", "start", "end", "tss",
               "length", "audit_candidates", "audit_elements", "audit_testable")
    checks[[file]] <- check_columns(x, y, file, keys = key, tolerance = 1e-9, relative = 5e-10, exact = exact)
}
write_comparisons(checks, if (Sys.getenv("HIC_ONLY_MAIN", "") == "yes") "32k.tsv" else "32kl.tsv")
