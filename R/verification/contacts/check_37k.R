# Rscript verification/contacts/check_37k.R
# The precision boundary for the two reference text tables was %.10g.
# The unrounded public measurements in the retained Parquet outputs
# must agree independently. No threshold crossing is allowed at 0.07,
# 0.15 or 0.30. Auxiliary grid means used the original float32 reduction.
source("verification/contacts/compare.R")
source("shared/formats.R")
out <- "37_nuclear/tables"
old <- "../investigations/nuclear/results"
private <- "/data2/codex/work/retained/nuclear/intervals"
checks <- list()
fields <- c("start", "end", "center", "width", "source_index", "nref", "ncg", "tss_dist")
for (key in c("requests", "combined")) {
    x <- readRDS(file.path(out, if (key == "requests") "requests.rds" else "public_profiles.rds"))
    y <- as.data.table(read_parquet(file.path(private, paste0(key, ".parquet"))))
    checks[[key]] <- check_columns(x, y, key, tolerance = 1e-10, relative = 1e-12, exact = fields)
    if (key == "combined") {
        for (cut in c(.07, .15, .30)) stopifnot(all((x$d8 >= cut) == (y$d8 >= cut)))
    }
}
for (file in c("site_values.tsv.gz", "zhao_signal.tsv.gz")) {
    x <- fread(file.path(out, file))
    y <- fread(file.path(old, file))
    checks[[file]] <- check_columns(x, y, file, keys = c("panel", "source_index"), tolerance = 1e-10,
                                    relative = 5e-10, exact = fields)
}
qc <- fread(file.path(out, "public_signal_checks.tsv"))
baseline <- fread(file.path(old, "public_signal_checks.tsv"))
checks$qc <- check_columns(qc, baseline, "public_measurement_qc", keys = c("mark", "chrom"),
     fields = c("intervals", "n", "error", "mean", "sha256"), exact = c("intervals", "n"),
     tolerance = 1e-13, relative = 6e-8)
full <- readRDS(file.path(out, "public_profiles.rds"))
for (id in unique(qc$mark)) {
    path <- file.path(private, paste0(id, ".parquet"))
    prior <- baseline[mark == id]
    stopifnot(all(prior$result_sha == digest::digest(file = path, algo = "sha256")),
              all(prior$index_sha == digest::digest(file = file.path(private, "requests.parquet"), algo = "sha256")))
    checks[[id]] <- check_columns(full, read_parquet(path), id, tolerance = 1e-10, relative = 1e-12)
}
write_comparisons(checks, "37k.tsv")
