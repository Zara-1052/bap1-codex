# Rscript verification/contacts/check_37stu.R
# Match exact IDs and memberships. The fitted controls crossed 10-digit
# archives and use L-BFGS-B with a 1e-8 gradient threshold. For individual
# unit-mass weights allow 1e-10 plus 1e-8 relative. For weight diagnostics
# and scaled outcomes allow 1e-8 plus 1e-8 relative. Require exact support,
# signs and nominal decisions, including allocation tail counts.
source("verification/contacts/compare.R")
source("shared/formats.R")
out <- "37_nuclear/tables"
old <- "../investigations/nuclear/results"
checks <- list()
features <- list(history_weights = c("target", "model", "source_index"),
                 temporal_split_weights = c("target", "model", "c", "h", "source_index"),
                 history_repeated_weights = c("target", "model", "rank_P7", "rank_P60", "source_index"))
rows <- list(
    history_matched.tsv.gz = c("target", "model", "stage", "mark", "method"),
    history_libraries.tsv.gz = c("target", "model", "track", "mark", "method"),
    history_balances.tsv.gz = c("target", "model", "mark"),
    temporal_split_samples.tsv = "track",
    temporal_split_libraries.tsv.gz = c("target", "model", "c", "h", "track", "mark", "method"),
    temporal_split_balance.tsv.gz = c("target", "model", "c", "h", "quantity"),
    temporal_split_effects.tsv.gz = c("target", "model", "c", "h", "stage", "mark", "method"),
    temporal_split_summary.tsv = c("target", "model", "stage", "mark", "method"),
    history_chromosomes.tsv.gz = c("target", "model", "stage", "mark"),
    history_repeated.tsv.gz = c("rank_P7", "rank_P60", "target", "model", "mark", "method", "stage"),
    history_repeated_balance.tsv = c("rank_P7", "rank_P60", "target", "model", "mark"),
    history_direct.tsv.gz = c("model", "mark", "method", "stage"),
    history_direct_splits.tsv = c("model", "mark", "method", "stage"))
target <- Sys.getenv("HISTORY_CHECK", "complete")
if (target == "matched") {
    rows <- rows[1:3]
    features <- features[1]
}
for (name in names(features)) {
    a <- readRDS(file.path(out, paste0(name, ".rds")))
    setDT(a)
    b <- as.data.table(read_parquet(file.path(old, paste0(name, ".parquet"))))
    fields <- switch(name, history_weights = c("w_high","w_low"), temporal_split_weights = c("high", "low"),
                     history_repeated_weights = c("weight_high", "weight_low"))
    for (field in fields) {
        set(a, j = paste0(field, "_included"), value = a[[field]] > 0)
        set(b, j = paste0(field, "_included"), value = b[[field]] > 0)
    }
    checks[[name]] <- check_columns(a, b, name, keys = features[[name]], exact = "center",
                 fields = setdiff(names(b), c("ess_high", "ess_low", "error")),
                 tolerance = 1e-10, relative = 1e-8)
    if (name == "temporal_split_weights") {
        checks$split_meta <- check_columns(a, b, "split weight metadata", keys = features[[name]],
              fields = c("ess_high", "ess_low", "error"), tolerance = 1e-8, relative = 1e-8)
    }
}
for (file in names(rows)) {
    a <- fread(file.path(out, file), na.strings = c("NA", ""))
    b <- fread(file.path(old, file), na.strings = c("NA", ""))
    for (x in list(a, b)) {
        for (field in intersect(names(x), c("delta", "lo", "hi", "min_split", "max_split"))) {
            set(x, j = paste0("sign_", field), value = sign(x[[field]]))
        }
        if ("p_perm" %in% names(x)) x[, c("tail","nominal") := .(round(p_perm * n_perm), p < .05)]
    }
    fields <- c("n_high", "n_low", "n_ctrl", "n_mut", "n_perm", "tail", "arm", "replicate", "size")
    if (file %in% c("history_repeated.tsv.gz", "history_repeated_balance.tsv")) fields <- c(fields, "high", "low")
    checks[[file]] <- check_columns(a, b, file, keys = rows[[file]], exact = fields, tolerance = 1e-8, relative = 1e-8)
}
write_comparisons(checks, paste0("37stu_", target, ".tsv"))
