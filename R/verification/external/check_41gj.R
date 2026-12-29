# Rscript verification/external/check_41gj.R
# 10 significant digits imply at most 5e-10 relative error for the printed
# contrasts. The absolute bound includes cancellation in differences of
# percentages, the R/SciPy t quantile solvers and accumulated means.
# Full precision control estimates use tighter relative bounds. Absolute
# errors measure the location of any failure, regardless of the threshold.
source("verification/external/estimates.R")
tables <- "41_development/tables"
reference <- "../investigations/development/results"
checks <- list()
key_fields <- list(tracks = c("track","method"), contrasts = c("mark","stage","method"),
                   interactions = c("mark","younger_stage","method"),
                   CG = c("region","mark","class","stage"),
                   CG_libraries = c("region","mark","class","sample"))
for (panel in c("frank","zic")) {
  for (group in names(key_fields)) {
    key <- paste(panel, group, sep = "_")
    file <- paste0(key,".tsv.gz")
    checks[[key]] <- compare_estimates(file.path(tables,file), file.path(reference,file),key,
      c("panel","subset","window",key_fields[[group]]),
      c(effect_fields,"early_signal","late_signal","value"),atol = 2e-10, rtol = 5.1e-10)
  }
}
controls <- list(ac_sensitivity = c("subset","stage","method"),
                 ac_sensitivity_libraries = c("subset","track","method"),
                 ac_holdout = c("subset","stage","n_bins","method"),
                 ac_holdout_all = c("subset","stage","split","n_bins","method"),
                 ac_holdout_support = c("subset","stage","split","n_bins"),
                 ac_match_weights = c("stage","split","anchor"))
for (key in names(controls)) {
  weights <- key == "ac_match_weights"
  file <- paste0(key, if (weights) ".tsv.gz" else ".tsv")
  # 9 significant digits for saved weights with no absolute floor. Zero
  # weights indicate a missing class and must remain exactly zero.
  checks[[key]] <- compare_estimates(file.path(tables,file),file.path(reference,file),key,controls[[key]],
    c(effect_fields,"value","wt_train","min_mut","max_mut","ess_early","ess_late","train_gap","wt_gap",
      "weight","minimum","maximum"), atol = if (weights) 0 else 2e-10, rtol = if (weights) 5.01e-9 else 1e-11)
}
save_comparison(do.call(rbind,checks),"verification/external/41gj.tsv")
