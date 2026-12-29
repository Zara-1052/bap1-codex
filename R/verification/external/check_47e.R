# Rscript verification/external/check_47e.R
# Counts, eligibility, missing values and every threshold comparison are
# exact. The region exchange keeps 9 significant digits. For correlations
# and quantiles allow one last printed digit at 10 digits or a 1e-12
# absolute difference for near-zero values from sums of 16 percentages.
source("verification/core/compare.R")
tables <- "47_progression/tables"
original <- "../investigations/progression/results"
checks <- list()
test <- function(tag,numeric_fields) {
  file <- paste0(tag,".tsv.gz")
  x <- read_tsv(file.path(tables,file))
  y <- read_tsv(file.path(original,file))
  compare_tables(x,y,tag,numeric_fields=numeric_fields,atol=1e-12,rtol=1e-9)
}
checks$summary <- test("summary",c("mean","sd","q10","q25","median","q75","q90"))
checks$directions <- test("directions",c("r","rho"))
for (panel in c("genes","grid","long")) for (metric in c("mc","hmc","total","share")) {
  tag <- paste(panel,metric,sep="_")
  file <- paste0(tag,".tsv.gz")
  x <- read_tsv(file.path(tables,file))
  y <- read_tsv(file.path(original,file))
  checks[[tag]] <- compare_tables(x,y,tag,numeric_fields=names(x)[6:ncol(x)],atol=1e-12,rtol=1e-8)
  for (field in names(x)[6:ncol(x)]) for (k in 0:2)
    stopifnot(identical(sign(x[[field]])*(abs(x[[field]])>k),sign(y[[field]])*(abs(y[[field]])>k)))
}
save_comparison(do.call(rbind,checks),"verification/external/47e.tsv")
