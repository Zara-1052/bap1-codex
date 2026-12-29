# Rscript verification/contacts/check_37s1.R
# Reproduce the exact first correction scenario and verify the repaired
# age-matched CPM numerators, denominator records and 10-digit values.
source("verification/contacts/compare.R")
out <- "37_nuclear/tables"
ref <- "../investigations/nuclear/results"
checks <- list()
for (name in c("history_access_sources.tsv", "history_access_sources_pooled.tsv", "history_access_controls.tsv.gz")) {
    root <- if (grepl("pooled", name)) "37_nuclear/historical" else out
    x <- fread(file.path(root, name))
    y <- fread(file.path(ref, name))
    keys <- if ("profile" %in% names(x)) "profile" else c("chrom", "center", "source_index")
    checks[[name]] <- check_columns(x, y, name, keys = keys, exact = c("GC", "counts", "nuclei"),
                                   tolerance = 1e-12, relative = 5e-10)
}
prior <- fread("37_nuclear/historical/cell_profile_changes.tsv")[profile == "P63_F_mature"]
log <- readLines("../logs/refined_history.log")
stopifnot(nrow(prior) == 1L, any(grepl(sprintf("%d / %d", prior$outside_initial_check, prior$n), log, fixed = TRUE)),
          any(grepl(sprintf("%.8f", prior$largest), log, fixed = TRUE)),
          any(grepl(sprintf("%.7f", prior$maximum_relative), log, fixed = TRUE)))
print(prior)
write_comparisons(checks, "37s1.tsv")
