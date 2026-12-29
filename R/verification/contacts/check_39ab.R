# Rscript verification/contacts/check_39ab.R
# Exact chromosomal populations, masks and counts. Compare effective
# depths and maximum differences after rounding to the 13-digit record.
# 1e-10 allows the different orders in the independent sums. Each score
# was already checked against 38n at 1e-7 relative for float32, 1e-10
# for double precision. Compare source identities in a separate ledger.
source("verification/contacts/compare.R")
out <- "39_contact_reviews/tables"
ref <- "../reviews/synthesis_partner_check/results"
checks <- list()
files <- list("depth.tsv.gz" = c("chrom", "start"), "dna_check.tsv" = "chrom",
              "contact_check.tsv" = c("chrom", "library"), "coverage_check.tsv" = "chrom")
for (file in names(files)) {
    x <- fread(file.path(out, file))
    y <- fread(file.path(ref, file))
    stopifnot(setequal(names(x), names(y)))
    exact <- setdiff(names(y), c("effective_minimum", "max_difference", "cv_raw", "cv_ice", "max_abs"))
    checks[[file]] <- check_columns(x, y, file, files[[file]], tolerance = 1e-10,
        relative = 1e-12, exact = exact)
}
support <- readRDS("38_gene_contacts/tables/map_support.rds")
for (ch in paste0("chr", 1:19)) {
    new <- readRDS(file.path(out, "map_review", paste0(ch, ".rds")))
    measured <- support[chrom == ch, .(valid, safe3)]
    checks[[ch]] <- check_columns(data.table(valid = new$valid, safe3 = new$safe), measured, paste("mask", ch))
}
write_comparisons(checks, "39ab_direct.tsv")
