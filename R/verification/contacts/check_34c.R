# Rscript verification/contacts/check_34c.R
# The same TMM text boundary was used in both studies. Require exact
# locations, row counts and observed counts and 1e-10 for log-ratios.
source("verification/contacts/compare.R")
source("shared/formats.R")
a <- readRDS("34_regional/tables/rna25_coverage.rds")
b <- read_parquet("/data2/codex/work/retained/contacts/rna25.parquet", columns = names(a))
stopifnot(!anyDuplicated(a, by = c("chrom", "start", "end")))
checks <- list(coverage = check_columns(a, b, "RNA activity", tolerance = 1e-10, relative = 1e-12,
                                       exact = c("start", "end", "cov_count", "cov_nonzero")))
write_comparisons(checks, "34c.tsv")
