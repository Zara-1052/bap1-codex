# Rscript verification/contacts/check_66t56.R
# Require all gene IDs, quintile, direction and rounding decisions
# unchanged. Allow 1e-11 absolute plus 1e-10 relative for solver,
# rank approximation and reporting precision. Check log tails directly.
source("verification/contacts/compare.R")
out <- "66_noncg/tables/legacy86"
lab <- "/data2/codex/repos/mariner_hi-c/biomodal/downstream/plots/visualizations/tables"
pairs <- c(tests_67.tsv = "67_statistics.tsv",ratio_rows.tsv.gz = "71_ratio_mecp2_summary.tsv",
            ratio_quintiles.tsv = "71_quintile_dose_response.tsv",ratio_partition.tsv = "71_variance_partition.tsv",
            ratio_models.tsv = "71_model_comparison.tsv",ratio_statistics.tsv = "71_statistics.tsv",
            ratio_standardized.tsv = "71_standardized_betas.tsv")
keys <- c("test","gene","ratio_quintile","component","model","test","predictor")
checks <- list()
for (i in seq_along(pairs)) {
    original <- as.data.table(read.delim(file.path(lab,pairs[i])))
    x <- as.data.table(read.delim(file.path(out,names(pairs)[i])))
    if (i %in% 4:5) x <- x[direction == "all"]
    checks[[i]] <- check_columns(x,original,pairs[i],keys[i],tolerance = 1e-11,relative = 1e-10,
                       exact = c("start","end","n","n_our","n_rest","ratio_quintile"))
    joined <- merge(x,original,by = keys[i])
    for (p in intersect(names(original),c("p","p_value","f_p","wilcox_p_vs_next"))) {
        a <- joined[[paste0(p,".x")]]
        b <- joined[[paste0(p,".y")]]
        stopifnot(identical(a < .05,b < .05),max(abs(log(a) - log(b)),na.rm = TRUE) < 1e-8)
    }
}
write_comparisons(checks,"66t56.tsv")
