# Exact cell membership, type, pool and every deposited value. Allow only
# rounding to 11 significant digits in the historical design summaries.
source("verification/contacts/compare.R")
source("shared/formats.R")
d <- "36_architecture/tables"
r <- "../investigations/architecture/results"
original <- read_npz("/data2/codex/work/retained/architecture/published.npz")
published <- readRDS(file.path(d, "published.rds"))
stopifnot(identical(rownames(published), original$ids), identical(dim(published), dim(original$colors)))
checks <- list()
for (name in c("animals.tsv","cells.tsv.gz","public_design.tsv")) {
    actual <- fread(file.path(d, name), strip.white = FALSE)
    archived <- fread(file.path(r, name), strip.white = FALSE)
    checks[[name]] <- check_columns(actual, archived, name,
         relative = if (name == "public_design.tsv") 5.1e-11 else 1e-15, exact = c("n","pairs","age"))
}
for (lo in seq.int(1L, nrow(published), by = 500L)) {
    rows <- seq.int(lo, min(nrow(published), lo + 499L))
    checks[[paste0("matrix", lo)]] <- check_columns(list(color = c(published[rows, ])),
        list(color = c(original$colors[rows, ])), paste0("color2 rows ", lo, "-", max(rows)))
}
write_comparisons(checks, "36b12.tsv")
