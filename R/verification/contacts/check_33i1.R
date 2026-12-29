# Rscript verification/contacts/check_33i1.R
# Require bit equality for all predictors before the rank and tree tests.
source("verification/contacts/compare.R")
source("shared/formats.R")
actual <- readRDS("33_compartments/tables/pc_predictors.rds")
expected <- read_parquet("/data2/codex/work/retained/contacts/pc_predictors.parquet")
stopifnot(identical(names(actual$features), names(expected)))
test <- list(check_columns(actual$features, expected, "all PC1 predictors"))
for (group in c("switch","pooled","early")) {
    y <- actual$labels[actual$labels[[group]]]
    x <- fread(file.path("../investigations/contacts/results", paste0("pc_scores_",group,"_ridge.tsv.gz")))
    test[[group]] <- check_columns(y,x,group,fields=c("chrom","start","b100"),exact=c("start","b100"))
}
write_comparisons(test, "33i1.tsv")
