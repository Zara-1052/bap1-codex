# Rscript verification/contacts/check_66c.R
# Release cells were rounded to 12 figures. Absolute 1e-12 for ordinary
# mean and regression arithmetic. Recomputed QL fits carry the independent
# 66b1 bound. Sign and FDR decisions must be unchanged.
source("verification/contacts/compare.R")
out <- "66_noncg/tables"
original <- "../investigations/noncg/results"
x <- readRDS(file.path(out, "deep_equal_gene.rds"))
y <- fread(file.path(original, "deep_gene.tsv.gz"))
fit <- grep("edger", names(y), value = TRUE)
fields <- setdiff(names(y), fit)
stopifnot(setequal(names(x), names(y)), identical(x$gene_id, y$gene_id))
for (label in fit) {
    if (grepl("fdr", label)) stopifnot(identical(x[[label]] < .05, y[[label]] < .05)) else
        stopifnot(identical(sign(x[[label]]), sign(y[[label]])))
}
checks <- list(
   check_columns(x,y,"regenerated laboratory coefficients", "gene_id", fields = fit, tolerance = 1e-8, relative = 1e-8),
   check_columns(x,y,"all equal-library contrasts","gene_id", fields = fields, tolerance = 1e-12, relative = 5.01e-12,
                 exact = names(y)[vapply(y, is.integer, TRUE)]),
   check_columns(fread(file.path(out,"deep_sample_summary.tsv")), fread(file.path(original,"deep_sample_summary.tsv")),
                 "per-sample summaries", c("sample_id","context"), tolerance = 1e-12, relative = 5.01e-12, exact = "n"))
write_comparisons(checks, "66c.tsv")
