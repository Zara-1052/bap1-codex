# Verify all fine-grid cells against the 12 original per-library arrays,
# including intermediate unrounded denominator and numerator counts.
# The two discrepancies are differences from quantized estimates. For
# weighted products allow 1e-12 plus floating error proportional to size.
source("verification/contacts/compare.R")
source("shared/formats.R")
out <- "36_architecture/tables"
ref <- "/data2/codex/work/scratch/architecture"
ids <- fread(file.path(out, "libraries.tsv"))$id
checks <- list()
for (id in ids) {
    actual <- readRDS(file.path(out, "fine", paste0(id, ".rds")))
    archived <- read_npz(file.path(ref, paste0(id, "_verify.npz")))
    stopifnot(identical(dim(actual$counts), dim(archived$y)))
    for (j in 1:4) {
        scheme <- dimnames(actual$counts)[[2]][j]
        checks[[paste(id, scheme)]] <- check_columns(list(count = c(actual$counts[, j, ])),
                list(count = c(archived$y[, j, ])), paste(id, scheme),
                exact = if (j <= 2) "count" else character(), tolerance = 1e-12, relative = 1e-12)
    }
}
checks[["errors"]] <- check_columns(fread(file.path(out, "recheck.tsv")),
      fread("../investigations/architecture/results/recheck.tsv"), "round-trip discrepancies",
      tolerance = 3e-10)
write_comparisons(checks, "36f2.tsv")
