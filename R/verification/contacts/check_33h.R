# Rscript verification/contacts/check_33h.R
# All fold, threshold and membership counts exact. 1e-11 absolute error
# for sums and ranks plus the original ten-digit relative printing limit.
source("verification/contacts/compare.R")
out <- "33_compartments/tables"
old <- "../investigations/contacts/results"
ids <- paste0("held_", c("young_ctrl","young_mut","adult_ctrl","adult_mut"))
keys <- list(trans_at_switches.tsv.gz = c("chrom","b100"),
             trans_held_folds.tsv.gz = c("subset", ids, "measure"),
             trans_correlation_folds.tsv.gz = c("outcome", ids, "measure"),
             trans_held_summary.tsv = c("subset","measure"),
             trans_correlations.tsv = c("outcome","measure"))
checks <- lapply(names(keys), function(file) {
    x <- fread(file.path(out, file))
    b <- fread(file.path(old, file))
    check_columns(x, b, file, keys[[file]], exact = c("n","n_min","n_max"), tolerance = 1e-11, relative = 5e-10)
})
old_table <- fread(file.path(out, "trans_held_summary.tsv"))
new_table <- fread(file.path(out, "trans_held_summary_ticks.tsv"))
change <- merge(old_table, new_table, by = c("subset","measure"), suffixes = c("", "_ticks"))
change[, difference := interaction_ticks - interaction]
change[, cross_zero := sign(interaction_ticks) != sign(interaction)]
print(change[, .(largest = max(abs(difference)), changes = sum(cross_zero)), by = subset])
write_precise(change, "verification/contacts/33h_changes.tsv")
write_comparisons(checks, "33h.tsv")
