# Rscript verification/contacts/check_37m.R
# Exact source order, rank and all reserved membership decisions.
# Quantile-group means use double precision; one shared design per mark.
# Allow 1e-9 for decimal conversion and t-distribution inversion.
source("verification/contacts/compare.R")
source("shared/formats.R")
out <- "37_nuclear/tables"
prior <- "../investigations/nuclear/results"
checks <- list()
keys <- list(timing = c("panel", "regime", "score", "stratified_by", "mark", "method", "stage"),
             timing_balance = c("panel", "regime", "score", "stratified_by", "measurement"),
             timing_libraries = c("panel", "regime", "score", "stratified_by", "track", "mark", "method"),
             absolute = c("panel", "history", "metric", "contrast"))
discrete <- c("n", "n_high", "n_low", "pseudocount", "n_ctrl", "n_mut", "n_perm", "p_perm")
log <- readLines("../logs/nuclear_time_groups.log")
for (label in c("lineage", "frank")) {
    base <- paste0(label, "_timing")
    x <- readRDS(file.path(out, paste0(base, "_groups.rds")))
    y <- as.data.table(read_parquet(file.path(prior, paste0(base, "_groups.parquet"))))
    stopifnot(!anyDuplicated(x, by = c("source_index", "score", "stratified_by")))
    checks[[label]] <- check_columns(x, y, paste(label, "groups"))
    entries <- readRDS(file.path(out, paste0(base, "_indices.rds")))
    quantities <- unique(rbindlist(lapply(entries, function(v) v$tag[, .(panel, regime, n)])))
    rows <- grep(paste0("^", label, " .+ eligible [0-9]+$"), log, value = TRUE)
    counts <- fread(text = paste(rows, collapse = "\n"), header = FALSE,
                    col.names = c("panel", "regime", "term", "n"))[, .(panel, regime, n)]
    checks[[paste(label, "eligible")]] <- check_columns(quantities, counts, paste(label, "eligible"), keys = c("panel", "regime"))
    for (name in names(keys)) {
        if (name == "absolute" && label == "lineage") next
        file <- if (name == "absolute") "timing_absolute.tsv" else paste0(label, "_", name, ".tsv.gz")
        a <- fread(file.path(out, file))
        b <- fread(file.path(prior, file))
        if ("delta" %in% names(a)) {
            for (m in list(a, b)) m[, c("direction", "lower", "upper", "nominal") := .(sign(delta), sign(lo), sign(hi), p < .05)]
        }
        checks[[file]] <- check_columns(a, b, file, keys = keys[[name]], exact = discrete, tolerance = 1e-9, relative = 1e-10)
    }
}
write_comparisons(checks, "37m.tsv")
