# Rscript verification/contacts/check_34h.R
# The lab release uses 15 digits. Allow 1e-12 absolute plus 1e-12 relative
# for re-solving the full-rank model. Printed ten-digit review estimates
# allow 5e-10 relative plus 1e-13 absolute for linear algebra.
source("verification/contacts/compare.R")
lab <- file.path(Sys.getenv("REPOS", "/data2/codex/repos"),
                 "mariner_hi-c/biomodal/downstream/plots/visualizations/tables")
out <- "34_regional/tables"
review <- "../investigations/contacts"
genes <- readRDS(file.path(out, "legacy_genes.rds"))
model <- readRDS(file.path(out, "legacy_model.rds"))
stopifnot(nrow(genes) == 20915L, nrow(model$design) == 483L,
          all(genes$gene[genes$complete] == model$gene), sum(model$hyper) == 227L,
          all(genes[complete == TRUE, me2_fdr] < .05))
# The historical table contains unquoted line breaks within the class.
# Check physical row count and every reconstructed gene in original order.
rows <- readLines(file.path(lab, "dnmt3a_vs_dnmt3b_pathway_attribution.tsv"))
selected <- genes[hyper == TRUE]
stopifnot(length(rows) == 1L + 2L * nrow(selected))
i <- seq.int(2L, length(rows), by = 2L)
text <- c(rows[1], paste0(rows[i], rows[i + 1L]))
stopifnot(all(lengths(strsplit(text, "\t")) == 13L))
pathway <- fread(text = paste(text, collapse = "\n"), sep = "\t", na.strings = "NA")
names_old <- c("U+K3" = "Convergent(K119ub + me3)", "U+K2" = "Convergent(K119ub + me2)",
               U = "DNMT3A viaH2AK119ub", K3 = "DNMT3B viaH3K36me3", K2 = "DNMT3A viaH3K36me2",
               unknown = "UnknownMechanism")
selected[, pathway := names_old[label]]
stopifnot(identical(selected$gene, pathway$gene), !anyDuplicated(pathway$gene))
original <- fread(file.path(review,"source/extended_logistic_regression_6mark.tsv"))
refit <- fread(file.path(out, "legacy_6mark.tsv"))
stopifnot(all(abs(refit$legacy - refit$reproduced) <= 1e-6))
checks <- list(
    check_columns(selected, pathway, "all ordered pathway fields", tolerance = 1e-15),
    check_columns(fread(file.path(out, "legacy_original_fit.tsv")), original, "lab logistic fit", "term",
                  tolerance = 1e-12, relative = 1e-12),
    check_columns(refit, fread(file.path(review, "results/legacy_6mark.tsv")), "audit IRLS", "term",
                  tolerance = 1e-13, relative = 5e-10, exact = c("genes","n_hyper")),
    check_columns(fread(file.path(out, "legacy_6mark_support.tsv")),
                  fread(file.path(review, "results/legacy_6mark_support.tsv")), "label support", "group"))
write_comparisons(checks, "34h.tsv")
