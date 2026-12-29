# Rscript verification/external/check_45op.R
# Eleven significant digits in archived tables. Ridge is independently
# solved in binary64 using Cholesky. Require exact stratum membership and
# 2e-8 absolute or 5.1e-11 relative for predictions and weighted effects,
# accounting for scaling and order of summation over ~100,000 loci.
source("verification/core/compare.R")
source("shared/formats.R")
tables <- "45_acquisition/tables"
original <- "../investigations/acquisition/results"
id <- c("early","late","held_sex")
key <- c(id,"model","match","arm")
keys <- list(calibrated=c("model","match","arm","measure"),calibrated_splits=key,
             calibrated_support=key,calibration_models=c(id,"mode","measurement"))
checks <- list()
for (name in names(keys)) {
  file <- paste0(name,".tsv")
  x <- read_tsv(file.path(tables,file))
  y <- read_tsv(file.path(original,file))
  exact <- c(keys[[name]],"cal_early","cal_adult","test_early","test_adult","matched","before","mass","strata")
  stopifnot(!anyDuplicated(x[keys[[name]]]),!anyDuplicated(y[keys[[name]]]))
  checks[[name]] <- compare_tables(x,y,name,keys[[name]],setdiff(names(y),exact),atol=2e-8,rtol=5.1e-11)
  if (name=="calibrated") {
    x$excludes_zero <- x$lo*x$hi>0
    y$excludes_zero <- y$lo*y$hi>0
    keep <- c(keys[[name]],"excludes_zero")
    checks$intervals <- compare_tables(x[keep],y[keep],"interval_status",keys[[name]])
  }
}
weights <- readRDS(file.path(tables,"age_weights.rds"))
old <- read_parquet(file.path(original,"age_weights.parquet"))
checks$weights <- compare_tables(weights,old,"age_weights",numeric_fields="weight",rtol=1e-14)
save_comparison(do.call(rbind,checks),"verification/external/45op.tsv")
