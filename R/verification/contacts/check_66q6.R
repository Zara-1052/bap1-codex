# Rscript verification/contacts/check_66q6.R
# Compare the direct re-extraction with the 202,574 canonical rows.
# Keep the earlier laboratory model difference separate. 1e-11 absolute
# for signal and log transforms, 1e-12 for coefficients of determination.
source("verification/contacts/compare.R")
source("66_noncg/feature_tables.R")
out <- "66_noncg/tables"
old <- "../investigations/noncg/results"
cache <- "/data2/codex/work/retained/noncg/legacy"
actual <- readRDS(file.path(out,"legacy_signals.rds"))
reference <- typed_features(read_parquet(file.path(cache,"signals.parquet")))
model <- fread(file.path(out,"legacy_models.tsv"))
earlier <- readLines("../investigations/noncg/records/legacy/GST_models.tsv.source")
data <- strsplit(grep("^(Binding level|Differential)\t", earlier, value = TRUE), "\t", fixed = TRUE)
stopifnot(length(data) == nrow(model), all(vapply(data, function(x) as.integer(x[3]), 1L) == model$n),
          all(vapply(data, function(x) x[1], "") == rep(c("Binding level","Differential"), each = 3L)),
          all(vapply(data, function(x) x[2], "") == rep(c("CG only","Chromatin only","Full (CG + Chromatin)"),2)))
model[, archived_R2 := vapply(data, function(x) as.numeric(x[4]), 0)]
model[, R2_difference := R2 - archived_R2]
write_precise(model,"verification/contacts/66q6_legacy_R2.tsv")
checks <- list(
   check_columns(actual,reference,"all original and independently derived signals",tolerance = 1e-11,exact = c("start","end")),
   check_columns(model,fread(file.path(old,"legacy_reproduction.tsv")),"legacy table",c("kind","model"),
                 tolerance = 1e-12,exact = "n"))
for (file in c("legacy_bw_qc.tsv","legacy_constants.tsv")) {
    x <- fread(file.path(out,file))
    y <- fread(file.path(old,file))
    key <- if (file == "legacy_bw_qc.tsv") c("label","chrom") else "mark"
    checks[[file]] <- check_columns(x,y,file,key,tolerance = 1e-12,
                          exact = c("n_queries","n_ctrl","n_mut","bp_measured","size","n_intervals"))
}
write_comparisons(checks,"66q6.tsv")
