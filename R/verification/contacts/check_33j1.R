# Rscript verification/contacts/check_33j1.R
# The workbook reconstructions are identical at the file level. At the
# locus handoff preserve ten-digit precision. Exact comparisons for IDs,
# class decisions, multiplicity and all counts. Absolute 1e-12 for means.
source("verification/contacts/compare.R")
original <- "../investigations/contacts/results"
out <- "33_compartments/tables"
files <- fread(file.path(original, "age_rna_files.tsv"))
files[, current := file.path("11_workbooks/tables", basename(path))]
files[, now := vapply(current, function(f) digest::digest(file = f, algo = "sha256"), "")]
stopifnot(all(files$now == files$sha256))
write_precise(files, "verification/contacts/33j1_inputs.tsv")
key <- list(age_rna_summary = c("cohort","rna"), age_rna_disjoint = c("cohort","ctrl_dev"),
        age_rna_correlations = c("chromatin","rna"), age_rna_by_gene = "gene", switch_original_genes = "group")
checks <- lapply(names(key), function(name) {
    path <- paste0(name,".tsv")
    x <- fread(file.path(out, path))
    y <- fread(file.path(original, path))
    exact <- names(y)[vapply(y, is.integer, TRUE)]
    check_columns(x, y, name, key[[name]], tolerance = 1e-12, relative = 5e-10, exact = exact)
})
write_comparisons(checks, "33j1.tsv")
