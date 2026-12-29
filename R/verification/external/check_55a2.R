# Rscript verification/external/check_55a2.R
# Numerical branch. Require bitwise results at every predicted percentage
# before interpreting remaining weight differences.
source("verification/core/compare.R")
source("shared/formats.R")
ordered <- Sys.getenv("BAP1_ORDER_OUTPUT","55_regulatory/ordered")
archive <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/regulatory_dna")
files <- list.files(ordered,pattern="^gain_quadratic_[12][12]_[FM].rds$")
stopifnot(length(files)==8L)
ev <- list()
for (name in files) {
  x <- readRDS(file.path(ordered,name))
  y <- read_parquet(file.path(archive,sub(".rds$",".parquet",name)))
  ev[[name]] <- compare_tables(x[names(y)],y,name)
}
save_comparison(do.call(rbind,ev),"verification/external/55a2.tsv")
