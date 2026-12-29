# Rscript verification/contacts/check_37fg.R
# Weighted sums follow different sparse reduction orders. Allow 1e-9 +
# 1e-11 relative for counts and reciprocal denominators. Welch inversion
# uses R qt versus SciPy ppf, allow 2e-9 in percentage points or 1e-10
# relative with strict sign, allocation and chromosome decisions.
source("verification/contacts/compare.R")
reference <- "../investigations/nuclear/results"
out <- "37_nuclear/tables"
studies <- strsplit(Sys.getenv("HIC_NUCLEAR_STUDIES", "lab100,public_unmasked,lab25"), ",", fixed = TRUE)[[1]]
checks <- list()
for (study in studies) {
    keys <- list(depth = "sample", enrichment = c("sample", "scale", "omit", "source", "target"),
                 contrasts = c("sample", "scale", "omit", "metric", "contrast"))
    if (study == "public_unmasked") keys$changes <- c("scale", "metric", "contrast")
    if (startsWith(study, "lab")) keys$effects <- c("scale", "metric", "contrast", "test")
    for (table in names(keys)) {
        suffix <- if (table %in% c("depth", "changes")) ".tsv" else ".tsv.gz"
        file <- paste0(study, "_", table, suffix)
        a <- fread(file.path(out, file))
        b <- fread(file.path(reference, file))
        if (table == "effects") {
            for (field in c("log2", "lo", "hi", "min_jk", "max_jk")) {
                set(a, j = paste0(field, "_positive"), value = a[[field]] > 0)
                set(b, j = paste0(field, "_positive"), value = b[[field]] > 0)
            }
            a[, p_below_05 := nominal < .05]
            b[, p_below_05 := nominal < .05]
        }
        checks[[file]] <- check_columns(a, b, file, keys = keys[[table]],
               tolerance = if (table == "effects") 2e-9 else 1e-9,
               relative = if (table == "effects") 1e-10 else 1e-11,
               exact = c("n", "bin_size", "pixels", "total", "cis", "trans", "valid_trans_raw",
                         "allocation_fraction", "n_same_sign"))
    }
}
write_comparisons(checks, paste0("37fg_", studies[1], ".tsv"))
