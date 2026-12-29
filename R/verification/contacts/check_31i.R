# Rscript verification/contacts/check_31i.R
# The historical programme printed three decimals on its simulation means,
# standard deviations and z statistics. Require exact values after this
# publication rounding. Legal counts and the original sample draws are
# discrete. Allow 1e-8 for aggregating thousands of placement probabilities.
source("verification/contacts/compare.R")
root <- "../reviews/audit_contacts"
folder <- "31_panels/tables"
hist <- "31_panels/historical"
checks <- list()
checks[["12 draws"]] <- check_columns(fread(file.path(hist, "test_space.tsv")),
    fread(file.path(root, "test_space.tsv")), "unmodified first twelve placement draws")
x <- fread(file.path(folder, "spatial_geometry.tsv"))
files <- list.files(file.path(root, "prefix_checks"), pattern = "_(fullpeak|summit).tsv$", full.names = TRUE)
old <- rbindlist(lapply(files, fread))
keys <- c("study", "mode", "query", "target")
checks[["geometry"]] <- check_columns(x, old, "prefix and legal placement expectations", keys,
    fields = c("archived_n", "archived_hits", "prefix_mean", "supported_n", "supported_hits", "legal_mean"),
    tolerance = 1e-8, exact = c("archived_n", "archived_hits", "supported_n", "supported_hits"))
# The source compares legal placements with the former simulated direction.
# Keep this definition separate from the analytic comparison in 31i.
joined <- merge(x, old[, .(study, mode, query, target, archived_z, archived_mean, archived_sd)], by = keys)
joined[, discrepancy_SE := (prefix_mean - archived_mean) / pmax(.0005, archived_sd / 100)]
joined[, sign_change := sign(archived_z) != sign(supported_hits - legal_mean)]
checks[["legacy"]] <- check_columns(joined, old, "analytical vs prior simulation", keys,
    fields = c("discrepancy_SE", "sign_change"), tolerance = 1e-8)
fwrite(joined, "verification/contacts/31i_prior_moments.tsv", sep = "\t")
loop <- x[study == "loops" & mode == "fullpeak"]
loop[, `:=`(QuerySet = query, TargetSet = target, n_query = archived_n, observed = archived_hits)]
checks[["colors"]] <- check_columns(loop, fread("../paper/sources/HM_in_loops_fullpeak_combined.csv"),
    "reconstructed base-pair colours", c("QuerySet", "TargetSet"),
    fields = c("log2FE", "log2OR", "jaccard", "overlap_bp", "expected_bp", "observed", "n_query"),
    tolerance = 1e-10, exact = c("overlap_bp", "expected_bp", "observed", "n_query"))
loop[, `:=`(N = supported_n, n = supported_n, actual = supported_hits, hits = supported_hits,
            expected = legal_mean, archived_OR = log2OR)]
checks[["legal"]] <- check_columns(loop, fread(file.path(root, "checks/spatial.tsv")),
    "whole-width eligible loop test", c("query", "target"), fields = c("archived_n", "archived_hits", "archived_OR",
        "n", "hits", "expected", "log2OE", "low", "high"), exact = c("archived_n", "archived_hits", "n", "hits"),
    tolerance = 1e-8)
checks[["enumerated"]] <- check_columns(loop, fread("../reviews/final/panel_spatial.tsv"),
    "independent legal-start recount", c("query", "target"), exact = c("N", "actual"), tolerance = 1e-8)
write_comparisons(checks, "31i_placements.tsv")
