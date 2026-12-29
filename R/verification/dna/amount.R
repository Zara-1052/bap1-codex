# Rscript verification/dna/amount.R
source("verification/core/compare.R")
base <- "08_pool_models/tables"
ref <- "../investigations/counts/results"
# Most summaries were printed with 10 or 11 significant digits. Allow
# 6e-10 relative for serialization and 1e-10 absolute for Student tails,
# quantile interpolation and small differences of means. Exact sign,
# cutoff, eligibility, cell, subset and family counts are required.
test <- function(name, keys, fields = character(), compressed = FALSE) {
  path <- paste0(name, if (compressed) ".tsv.gz" else ".tsv")
  a <- read_tsv(file.path(base, path))
  b <- read_tsv(file.path(ref, path))
  if (compressed) {
    fields <- grep("_q|_delta|total_hi|total_lo", names(a), value = TRUE)
    for (field in grep("_q", fields, value = TRUE)) {
      stopifnot(identical(a[[field]] < .05, b[[field]] < .05))
    }
  }
  compare_tables(a,b,name,keys,fields,1e-10,6e-10)
}
checks <- list(
 test("models", c("unit","design","method","mark","subset"), c("mean","median","q10","q90","median_called_abs")),
 test("enrichment",c("unit","design","method","mark","annotation","direction"),
      c("risk","ref_risk","difference","lo","hi","odds_ratio","risk_ratio","draws_all_cells","odds_lo","odds_hi","ratio_lo","ratio_hi")),
 test("joint", c("unit","design","subset","method","m","h")),
 test("equivalence",c("unit","design","margin","subset")),
 test("unmoderated",c("unit","group","margin")),
 test("paired_risks",c("design","category","subset","rule","first","second"),
      c("first_difference","second_difference","value","lo","hi")),
 test("peak_effects",c("design","category","subset","mark"),
      c("target_mean","target_median","target_p10","target_p90","ref_mean","ref_median","ref_p10","ref_p90",
        "batch1","batch2","min_pair","max_pair","library_lo","library_hi","value","lo","hi")),
 test("peak_pools",c("design","category","subset","mark","sample"),c("target","ref","diff")))
for (unit in c("genes","peaks")) for (model in c("sex","sex_batch")) {
  name <- paste(unit, model, "equivalence", sep = "_")
  checks[[name]] <- test(name, "source_idx", compressed = TRUE)
}
save_comparison(do.call(rbind, checks), "verification/dna/amount.tsv")
