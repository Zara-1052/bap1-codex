# Rscript verification/external/check_41de.R
# The exchange table prints 9 significant digits. Recreate its exact decimal
# values from the original float32 before testing. Workbook fields and logs
# have a 4e-15 relative allowance for Excel/TSV decoding and log2 arithmetic.
source("verification/core/compare.R")
source("shared/formats.R")
tables <- "41_development/tables"
original <- "../investigations/development/results"
# Recovered from the original inputs in replay_41_history.py.
retained <- file.path("verification/external/iterations/41",
    Sys.getenv("BAP1_REPLAY_41","history1"),"retained/development")
data.table::setDTthreads(2L)
mm9 <- readRDS(file.path(tables, "frank_mm9.rds"))
fields <- grep("_r[123]$", names(mm9), value = TRUE)
mm9[fields] <- lapply(mm9[fields], function(x) as.numeric(sprintf("%.9g", x)))
ev <- list(compare_tables(mm9, file.path(original, "frank_mm9.tsv.gz"), "clusters",
                          numeric_fields = fields, rtol = 2e-15),
  compare_tables(readRDS(file.path(tables, "mm10_frank.rds")),
                 file.path(original, "mm10_frank.tsv.gz"), "mm10_frank"))
for (panel in c("frank","zic")) {
  input <- readRDS(file.path(tables, panel, "anchors.rds"))
  numeric <- if (panel == "frank") fields else c("zic_p7","zic_p60","zic_log_change","zic_log_mean")
  tsv <- if (panel == "frank") "frank_sites.tsv.gz" else "zic_anchors.tsv.gz"
  ev[[tsv]] <- compare_tables(input, file.path(original, tsv), tsv, numeric_fields = numeric,
                               rtol = 4e-15, atol = if (panel == "frank") 0 else 1e-15)
  ref <- read_parquet(file.path(retained,panel,"anchors.parquet"))
  ev[[panel]] <- compare_tables(input, ref, panel, numeric_fields = numeric,
                                 rtol = 4e-15, atol = if (panel == "frank") 0 else 1e-15)
}
save_comparison(do.call(rbind,ev), "verification/external/41de_rebuilt.tsv")
