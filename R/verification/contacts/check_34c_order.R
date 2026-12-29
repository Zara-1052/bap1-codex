# Rscript verification/contacts/check_34c_order.R
# Compare the elementary arithmetic order used by the histogram trees.
# Retain the previously checked native means as distinct inputs to 45 and 46.
source("verification/contacts/compare.R")
source("shared/formats.R")
out <- "34_regional/tables"
native <- readRDS(file.path(out,"rna25_coverage.rds"))
ordered <- readRDS(file.path(out,"rna25_coverage_ordered.rds"))
old <- read_parquet("/data2/codex/work/retained/contacts/rna25.parquet", columns = names(native))
checks <- list(original = check_columns(native, readRDS("verification/contacts/coverage_native/rna25_coverage.rds"),
                                        "original native means"),
               ordered = check_columns(ordered,old,"ordered means"))
write_comparisons(checks,"34c_order.tsv")
