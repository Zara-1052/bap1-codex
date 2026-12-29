# Rscript verification/contacts/check_31e.R
# All original rendered counts and rounded null moments must agree exactly,
# with 1e-12 for finite-decimal P, effect and interval serialization.
source("verification/contacts/compare.R")
folder <- "31_panels/historical"
original <- "../reviews/audit_contacts/checks"
lab <- file.path(Sys.getenv("LAB_RS", "/data2/rs_256"), "workdir/overlap/runs/261206_TAD_chr1chr2_fix")
checks <- list()
x <- fread(file.path(folder, "archive_labels.tsv"))
x[, `:=`(expected = round(expected, 2), log2FE = round(log2FE, 4), log2OR = round(log2OR, 4),
           z = round(z, 3), null_mean = round(null_mean, 2))]
feeds <- list(marks = "../paper/sources/HM_in_TAD_cmpt_fullpeak_combined_results.csv",
              tads = file.path(lab, "TAD_in_cmpt/TAD_in_cmpt_combined_results.csv"),
              loops = "../paper/sources/loop_in_cmpt_combined_results.csv",
              deg = "../paper/sources/DEG_in_loops_combined_results.csv")
rows <- list(marks = x[panel == "1C" & !startsWith(QuerySet, "TAD_")],
             tads = x[panel == "1C" & startsWith(QuerySet, "TAD_")],
             loops = x[panel == "2E" & startsWith(QuerySet, "loops_")],
             deg = x[panel == "2E" & startsWith(QuerySet, "DEG_")])
for (id in names(feeds)) {
    y <- fread(feeds[[id]])
    checks[[id]] <- check_columns(rows[[id]], y, paste(id, "archived draws"), c("QuerySet", "TargetSet"),
                                   tolerance = 1e-12, exact = setdiff(names(y), c("padj", "p_perm")))
}
checks[["support"]] <- check_columns(fread(file.path(folder, "support.tsv")),
    fread(file.path(original, "support.tsv")), "historical overlap support", "query")
old <- fread(file.path(folder, "old_loop_effects.tsv"))
setnames(old, c("comparison_hits", "comparison_n", "lo", "hi"), c("others", "n_other", "low", "high"))
checks[["fixed"]] <- check_columns(old, fread(file.path(original, "fixed.tsv")),
   "first loop-unit correction", c("query", "target"), exact = c("hits", "n", "others", "n_other"), tolerance = 1e-12)
write_comparisons(checks, "31e_backgrounds.tsv")
