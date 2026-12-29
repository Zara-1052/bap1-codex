# Rscript verification/contacts/check_33k1.R
# Ten significant digits plus 1e-12 absolute for means and balancing.
# Exact discrete checks for all contacts, coordinates and gene decisions.
source("verification/contacts/compare.R")
out <- "33_compartments/tables"
prior <- "../investigations/contacts/results"
files <- fread(file.path(prior, "switch_RNA_files.tsv"))
files[, current := file.path("11_workbooks/tables", basename(path))]
files[basename(path) == "adult_te_age_sex_adjusted_genes.tsv", current := file.path("10_rna/tables", basename(path))]
files[basename(path) == "recovered_interaction.R", current := path]
files[, now := vapply(current, function(f) digest::digest(file = f, algo = "sha256"), "")]
stopifnot(all(files$now == files$sha256))
write_precise(files, "verification/contacts/33k1_inputs.tsv")
keys <- list(switch_atlas.tsv = "gene", switch_atlas_summary.tsv = "subset",
             switch_reversal.tsv = "gene", switch_RNA_sample_log2.tsv = "gene", switch_stability.tsv = NULL)
checks <- lapply(names(keys), function(file) {
    x <- fread(file.path(out, file))
    y <- fread(file.path(prior, file))
    exact <- names(y)[vapply(y, is.integer, TRUE)]
    check_columns(x, y, file, keys[[file]], tolerance = 1e-12, relative = 5e-10, exact = exact)
})
write_comparisons(checks, "33k1.tsv")
