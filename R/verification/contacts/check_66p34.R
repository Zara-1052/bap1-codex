# Rscript verification/contacts/check_66p34.R
# Exact marker, assay, position, coverage and count checks. R and Python
# interpolation may differ in the last place. Allow 1e-12 absolute and
# half a printed digit at eight significant digits for the source table.
source("verification/contacts/compare.R")
out <- "66_noncg/tables"
old <- "../investigations/noncg/results"
archive <- "/data2/codex/work/retained/noncg/src/X03453.1.fa"
log <- readLines("../investigations/noncg/logs/marker_check.log")
stopifnot(any(log == paste("Cre marker", digest::digest(file = archive, algo = "sha256"))))
keys <- list(puc19_marker_check.tsv = "reference", puc_ch_inputs.tsv = "path",
             puc_ch_scenarios.tsv = c("sample_id","window"))
checks <- lapply(names(keys), function(file) {
    x <- fread(file.path(out,file))
    y <- fread(file.path(old,file))
    check_columns(x, y, file, keys[[file]], tolerance = 1e-12, relative = 5e-8,
                  exact = names(y)[vapply(y, is.integer, TRUE)])
})
write_comparisons(checks,"66p34.tsv")
