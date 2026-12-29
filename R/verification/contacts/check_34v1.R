# Rscript verification/contacts/check_34v1.R
# All fields feed a high-dimensional constrained optimizer below.
# Verify exact unrounded measurements and missingness before comparing
# the ten-digit export. No differences are allowed in the binary matrix.
source("verification/contacts/axis_comparison.R")
source("shared/formats.R")
old <- as.data.table(read_parquet(file.path(axis_retained,"context25.parquet")))
if (is.list(old$single)) old[, single := vapply(single,function(x) if (length(x)) as.character(x) else NA_character_,"")]
current <- readRDS(file.path(axis_tables,"context25.rds"))
stopifnot(setequal(names(current),names(old)))
checks <- list(inputs = check_columns(current,old,"all contexts"),
    compact = check_axis_table("k36_minimal.tsv.gz",c("chrom","start"), c("all_CAC_n","far_CAC_n"),tolerance = 1e-12))
write_comparisons(checks,"34v1.tsv")
