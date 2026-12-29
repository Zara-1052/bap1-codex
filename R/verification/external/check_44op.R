# Rscript verification/external/check_44op.R
# Nine digit release. Allow 2e-10 absolute for reduction order and
# subtraction near zero. Retain direction changes as discrete failures.
source("verification/core/compare.R")
tables <- "44_valleys/tables"
ref <- "../investigations/valleys/results"
data.table::setDTthreads(1L)
ev <- list()
keys <- c("support","window","panel","group","state","category","reference","measure")
for (name in c("P39","P39Gu","both","bothGu","chromatin")) {
  file <- paste0("external_",name,".tsv.gz")
  x <- read_tsv(file.path(tables,file))
  y <- read_tsv(file.path(ref,file))
  fields <- c("value","lo","hi","min_split","max_split")
  for (key in fields) {
    x[[paste0(key,"_sign")]] <- sign(x[[key]])
    y[[paste0(key,"_sign")]] <- sign(y[[key]])
  }
  stopifnot(!anyDuplicated(x[keys]),!anyDuplicated(y[keys]))
  ev[[name]] <- compare_tables(x,y,name,keys,fields,atol=2e-10,rtol=5.01e-9)
}
file <- "chromatin_at_anchors.tsv.gz"
x <- read_tsv(file.path(tables,file))
ev$tracks <- compare_tables(x,file.path(ref,file),"summit_chromatin",
                            numeric_fields=names(x)[21:ncol(x)],atol=2e-14,rtol=5.01e-9)
save_comparison(do.call(rbind,ev),"verification/external/44op.tsv")
