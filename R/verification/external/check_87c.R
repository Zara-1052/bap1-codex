# Rscript verification/external/check_87c.R
# The original scratch file is used only here, to require every
# transferred input and feature choice before testing predictions.
source("verification/external/activity_compare.R")
x <- read_activity("transfer")
y <- read_parquet(file.path(earlier,"x.parquet"))
stopifnot(identical(names(x),names(y)))
tests <- list(inputs=compare_tables(x,y,"all 155 fields"))
for (name in c("transfer_terms.tsv","transfer_tests.tsv"))
  tests[[name]] <- compare_tables(activity_result(name),file.path(original,name),name)
folds <- activity_result("transfer_folds.tsv.gz")
stopifnot(all(folds$ref==y$ref),all(folds$block==(y$chr_n-1L)%%5L))
save_comparison(do.call(rbind,tests),"verification/external/87c.tsv")
