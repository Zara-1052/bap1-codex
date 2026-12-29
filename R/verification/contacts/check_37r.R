# Rscript verification/contacts/check_37r.R
# Check all 10-digit source outputs within half their last significant
# digit and small double-precision summation and quantile errors.
source("verification/contacts/compare.R")
source("shared/formats.R")
out <- "37_nuclear/tables"
ref <- "../investigations/nuclear/results"
checks <- list()
keys <- list(normal_lineage_scores = "source_index", normal_frank_scores = "source_index",
             normal_correlations = c("panel", "region", "first", "second"),
             normal_balance = c("panel", "reference", "rule", "measure"),
             normal_pools = c("panel", "reference", "rule", "track", "mark", "method"),
             normal_effects = c("panel", "reference", "rule", "mark", "method", "stage"),
             normal_comparisons = c("panel", "first", "second", "mark", "method", "stage"))
for (name in names(keys)) {
    file <- paste0(name, ".tsv.gz")
    x <- fread(file.path(out, file))
    y <- fread(file.path(ref, file))
    if ("delta" %in% names(x)) {
        for (m in list(x, y)) {
            m[, c("direction", "lower", "upper", "nominal", "tail") :=
                  .(sign(delta), sign(lo), sign(hi), p < .05, round(n_perm * p_perm))]
        }
    }
    checks[[file]] <- check_columns(x, y, file, keys = keys[[name]], tolerance = 1e-10, relative = 5e-10,
                 exact = c("center", "mid_bin", "time_group", "high", "low", "n", "n_ctrl", "n_mut", "n_perm", "tail"))
}
for (label in c("lineage", "frank")) {
    prefix <- paste0("normal_", label, "_groups")
    a <- readRDS(file.path(out, paste0(prefix, ".rds")))
    b <- read_parquet(file.path(ref, paste0(prefix, ".parquet")))
    stopifnot(!anyDuplicated(a, by = c("source_index", "reference", "rule")))
    checks[[prefix]] <- check_columns(a, b, prefix)
}
omit <- grep("^omitting", readLines("../logs/normal_age_alignment.log"), value = TRUE)
groups <- fread(file.path(out, "normal_exclusions.tsv"))
stopifnot(length(omit) == nrow(groups))
for (i in seq_len(nrow(groups))) {
    stopifnot(grepl(groups$panel[i], omit[i]), grepl(groups$reference[i], omit[i]), grepl(groups$rule[i], omit[i]),
              grepl(paste0("'high': np.int64(", groups$high[i], ")"), omit[i], fixed = TRUE),
              grepl(paste0("'low': np.int64(", groups$low[i], ")"), omit[i], fixed = TRUE))
}
write_comparisons(checks, "37r.tsv")
