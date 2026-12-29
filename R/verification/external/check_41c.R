# Rscript verification/external/check_41c.R
# Percentiles were stored as float32. Require exact agreement for all cells.
source("verification/core/compare.R")
source("shared/formats.R")
public <- readRDS("41_development/tables/public_calls.rds")
ref <- read_parquet(file.path(Sys.getenv("BAP1_WORK", "/data2/codex/work"),
                              "retained/development/public_calls.parquet"))
evidence <- rbind(compare_tables(public, ref, "public_calls"),
  compare_tables("41_development/tables/public_calls_sources.tsv",
                 "../investigations/development/results/public_calls_sources.tsv", "public_sources"))
save_comparison(evidence, "verification/external/41c.tsv")
