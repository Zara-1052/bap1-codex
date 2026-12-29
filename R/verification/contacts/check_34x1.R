# Rscript verification/contacts/check_34x1.R
# Preserve all original feasibility and duality bounds. Numerical
# thresholds are 1e-10 per normalized weight, 1e-8 for standardized
# differences and numerical diagnostics plus the ten-digit file boundary.
# Zero versus positive mass is discrete, including near solver boundaries.
source("verification/contacts/axis_comparison.R")
source("34_regional/four_groups.R")
controls <- c("n_quantiles","mark","balance")
new <- readRDS(file.path(axis_tables,"k36_balance_weights.rds"))
old <- as.data.table(read_parquet(file.path(axis_retained,"k36_balance.parquet")))
keys <- c(controls,"chrom","start")
checks <- list(support = check_axis_table("k36_balance_support.tsv",controls,tolerance = 1e-8),
    diagnostics = check_axis_table("k36_balance_checks.tsv.gz",c(controls,"feature"),tolerance = 1e-8),
    positive = check_columns(new[weight > 0],old,"positive weights",keys,tolerance = 1e-10))
# The source archive retained only positive weights. Restore the extreme
# populations directly from qcut to check all zero assignments too.
pd <- reticulate::import("pandas",convert = FALSE)
labels <- readRDS(file.path(axis_tables,"k36_balance_design.rds"))$membership
data <- as.data.table(read_parquet(file.path(axis_retained,"context25.parquet")))
groups <- function(x,nq) as.integer(array_from_file(pd$qcut(pd$Series(x),nq,labels = FALSE)$to_numpy())) + 1L
for (nq in c(3L,5L)) for (mark in c("pooled","control")) {
    state <- if (mark == "pooled") k36_level else k36_control
    ref <- data[, ..bed_keys]
    ref[, u := groups(data[[ub_change]],nq)]
    ref[, k := groups(data[[state]],nq)]
    ref[, keep := k %in% c(1L,nq) & u %in% c(1L,nq)]
    ref[keep == TRUE, arm := 1L + 2L*(k == 1L) + (u == 1L)]
    id <- paste(nq,mark)
    checks[[id]] <- check_columns(labels[[id]],ref,id)
}
counts <- new[, .(n = .N, positive = sum(weight > 0), mass = sum(weight), effective = 1/sum(weight^2)),
              by = c(controls,"arm")]
stopifnot(all(new$weight >= 0),max(abs(counts$mass - 1)) < 1e-12)
write_precise(counts,"verification/contacts/34x1_counts.tsv")
write_comparisons(checks,"34x1.tsv")
