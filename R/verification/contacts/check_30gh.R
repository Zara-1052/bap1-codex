# Rscript verification/contacts/check_30gh.R
# The published assignment statistics were saved, though the permutations
# themselves were not. Test ALL reconstructed draws in source order.
# Use 1e-10 absolute for repeated linear sums, 1e-11 for correlations and
# stratum medians. All classifications and hit counts are exact.
source("verification/contacts/compare.R")
prior <- "../reviews/audit_contacts/loops"
folder <- "30_loops/tables"
checks <- list()
for (file in c("calls", "transitions")) {
    x <- fread(file.path(folder, paste0(file, ".tsv")))[!rule %in% c("old_choice_bed", "lab")]
    ref <- fread(file.path(prior, paste0(file, ".tsv")))
    keys <- if (file == "calls") c("age", "rule") else c("age", "rule", "subset", "original", "retest")
    checks[[file]] <- check_columns(x, ref, file, keys, exact = setdiff(names(ref), "common_rho"), tolerance = 1e-11)
}
for (stage in c("adult", "P13")) {
    file <- paste0(stage, "_ranking.tsv")
    checks[[stage]] <- check_columns(fread(file.path(folder, file)), fread(file.path(prior, file)),
        paste(stage, "ranking"), c("age", "shape", "resolution", "historical"),
        exact = c("q_hits", "n"), tolerance = 1e-11)
}
for (file in c("ranking_strata.tsv", "ranking_diagnostic.tsv", "ranking_draws.tsv.gz")) {
    x <- fread(file.path(folder, file), na.strings = c("NA", ""))
    y <- fread(file.path(prior, file), na.strings = c("NA", ""))
    checks[[file]] <- check_columns(x, y, file, tolerance = 1e-10,
        exact = c("age", "shape", "match", "chr1", "span_bin", "n", "n_hit", "hits",
                  "n_varied", "strata", "n_at_least", "draws"))
    if (file == "ranking_diagnostic.tsv") {
        checks[["hits"]] <- check_columns(x[measure == "n_hit"], y[measure == "n_hit"],
            "permutation count order statistics", fields = c("actual", "lo", "hi", "n_at_least"))
    }
}
write_comparisons(checks, "30gh_reassignments.tsv")
