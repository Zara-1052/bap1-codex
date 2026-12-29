# Rscript verification/external/check_59i.R
# Same binary log2 and addition order. Require exact screens and values.
source("verification/core/compare.R")
source("59_masking/paired_signals.R")
tests <- list()
for (study in c("ub_6","ub_3")) {
  x <- readRDS(file.path(mask_tables,paste0("raw_",study,".rds")))
  z <- read_parquet(paste0("verification/external/iterations/59/rematch/",study,"_raw.parquet"))
  tests[[study]] <- compare_tables(x,z,study)
}
save_comparison(do.call(rbind,tests),"verification/external/59i.tsv")
