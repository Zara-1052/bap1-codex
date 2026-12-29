# Rscript verification/dna/call_sets.R
source("verification/core/compare.R")
new <- "08_pool_models/tables"
ref <- "../investigations/assay_model/results"
# Discrete membership summaries must agree exactly. Raw averages and
# risks use ordinary double precision. No stored draw array was available,
# so test all archived percentiles from the regenerated multinomial draws.
checks <- list()
for (family in c("P12_exact","P12_rounded","adult_rounded")) for (table in c("tested","both","enrichment")) {
  file <- paste0(family, "_", table, ".tsv")
  keys <- switch(table, tested = c("unit","model","mark","subset"),
                 both = c("unit","method","sign_m","sign_h"), enrichment = c("model","mark","selection"))
  continuous <- switch(table, tested = "middle_abs_pp", both = character(),
        enrichment = c("risk","ref_risk","difference","lo","hi","odds_ratio","risk_ratio",
                       "draws_all_cells","odds_lo","odds_hi","ratio_lo","ratio_hi"))
  checks[[file]] <- compare_tables(file.path(new,file), file.path(ref,file), file, keys,
                                   continuous, atol = 1e-12, rtol = 1e-12)
}
save_comparison(do.call(rbind, checks), "verification/dna/call_sets.tsv")
