# Rscript verification/contacts/check_31c.R
# Exact keys, membership, counts, signs and printed values. For unrounded
# labels, 1e-12 absolute for probabilities and 1e-9 for weighted aggregates
# allow floating point summation across autosomes and serialization.
source("verification/contacts/compare.R")
folder <- "31_panels/tables"
prior <- "../reviews/paper_supplement"
checks <- list()
shuffle <- fread("31_panels/historical/early_shuffle.tsv")
shuffle[, `:=`(expected = round(expected, 2), log2FE = round(log2FE, 4), log2OR = round(log2OR, 4),
                z = round(z, 3), null_mean = round(null_mean, 2))]
checks[["draws"]] <- check_columns(shuffle, fread(file.path(prior, "archive.tsv")),
    "P12 archival simulations", c("QuerySet", "TargetSet"), tolerance = 1e-12,
    exact = c("n_query", "n_universe", "n_target_in_universe", "observed", "expected", "log2FE",
              "log2OR", "z", "null_mean"))
checks[["support"]] <- check_columns(fread(file.path(folder, "early_support.tsv")),
    fread(file.path(prior, "support.tsv")), "P12 tested peak overlap", "query")
members <- fread(file.path(folder, "early_members.tsv.gz"))
checks[["regions"]] <- check_columns(members, fread(file.path(prior, "membership.tsv.gz")),
    "P12 eligibility and P13 hits", c("assay", "chrom", "start", "end"))
for (set in c("variants", "estimates")) {
    x <- fread(file.path(folder, paste0("early_", set, ".tsv")))
    y <- fread(file.path(prior, paste0(set, ".tsv")))
    checks[[set]] <- check_columns(x, y, paste("P12", set), c("query", "target", "spec"), tolerance = 1e-9,
        exact = c("archived_hits", "archived_n", "hits", "n", "other_hits", "other_n", "matched_hits", "matched_n"))
}
write_comparisons(checks, "31c_early.tsv")
