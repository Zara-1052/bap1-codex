# Compare all passing nuclei, every membership and the stored final
# checkpoint. Preserve the original parser cutoff and % .11g export.
source("verification/contacts/compare.R")
source("shared/formats.R")
out <- "36_architecture/tables"
r <- "../investigations/architecture/results"
retained <- "/data2/codex/work/retained/architecture"
current <- file.path(retained, "stream_current.npz")
final <- file.path(retained, "pooled.npz")
checks <- list()
for (name in c("archive_members.tsv.gz","pair_checks.tsv.gz","color_checks.tsv.gz")) {
    actual <- fread(file.path(out, name))
    ref <- fread(file.path(r, name))
    exact <- setdiff(names(ref), c("xa","ultra","ultra_diff","max_error"))
    checks[[name]] <- check_columns(actual, ref, name, exact = exact,
        tolerance = if (name == "pair_checks.tsv.gz") 1e-16 else 0, relative = 5.1e-11)
}
progress <- fread(file.path(out, "stream_progress.tsv"))
initial <- readLines("../investigations/architecture/logs/stream_check.log")
initial_scores <- as.integer(strsplit(initial[2], " ")[[1]][4])
initial_max <- as.numeric(tail(strsplit(initial[3], " ")[[1]], 1))
checks[["progress"]] <- check_columns(progress[1], data.table(n = 1200, scores = initial_scores,
                 n_miss = 0, n_bad = 0, same = 1200, max_error = initial_max), "first 1,200 cells")
a <- read_npz(current, c("ids","colors"))
b <- read_npz(file.path(retained, "calculated.npz"))
stopifnot(identical(a$ids, b$ids), identical(dim(a$colors), dim(b$colors)))
for (k in 1:6) {
    i <- ((k-1)*1000+1):if (k == 6L) nrow(a$colors) else k*1000
    checks[[paste0("cells", k)]] <- check_columns(list(value = c(a$colors[i, ])),
                list(value = c(b$colors[i, ])), paste("final checkpoint", k))
}
pools <- fread(file.path(out, "pool_totals.tsv"))
for (key in pools$pool) {
    checks[[key]] <- check_columns(list(count = read_npz(current,key)[[key]]),
                list(count = read_npz(final,key)[[key]]), paste("final checkpoint", key))
}
write_comparisons(checks, "36b4.tsv")
