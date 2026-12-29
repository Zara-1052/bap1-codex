# Rscript verification/contacts/check_66a1.R
# Exact counts, IDs, recorded sex and genotype. Twelve significant digits
# allow 5e-12 relative error in published fractions and quality metrics.
source("verification/contacts/compare.R")
out <- "66_noncg/tables"
prior <- "../investigations/noncg/results"
key <- list(deep_meta.tsv = "sample_id", pilot_qc.tsv = "sample_id",
            pilot_mbias.tsv = c("sample_id","chrom_group","trim_either_end","context"))
tests <- lapply(names(key), function(name) {
    x <- fread(file.path(out, name), integer64 = "double")
    y <- fread(file.path(prior, name), integer64 = "double")
    exact <- c(names(y)[vapply(y, is.integer, TRUE)],"total_mapped","meth","n")
    check_columns(x, y, name, keys = key[[name]], relative = 5.01e-12, exact = exact)
})
write_comparisons(tests, "66a1.tsv")
