# Rscript verification/external/check_55b2.R
# The ordered branch targets exact archived weights, including the
# original 11-digit text export. Quantify source and display differences.
source("verification/core/compare.R")
source("shared/formats.R")
source("shared/precision.R")
data.table::setDTthreads(1L)
ordered <- Sys.getenv("BAP1_ORDER_OUTPUT","55_regulatory/ordered")
old <- "../investigations/regulatory_dna/results"
native <- "55_regulatory/tables"
ev <- list()
changes <- list()
for (tag in c("gain_quadratic_main_weights","upward_ub_weights")) {
  file <- paste0(tag,".rds")
  text <- paste0(tag,".tsv.gz")
  compressed <- tag=="upward_ub_weights"
  x <- readRDS(file.path(ordered,file))
  a <- if (compressed) read_tsv(file.path(ordered,text)) else x
  original <- if (compressed) read_tsv(file.path(old,text)) else read_parquet(file.path(old,paste0(tag,".parquet")))
  first <- if (compressed) read_tsv(file.path(native,text)) else readRDS(file.path(native,file))
  keys <- setdiff(names(x),c("weight","T","H","M","ub_c","ub_d"))
  key <- function(d) do.call(paste,d[keys])
  ix <- match(key(x),key(first))
  stopifnot(!anyNA(ix),!anyDuplicated(key(x)),!anyDuplicated(key(first)))
  prior <- first$weight[ix]
  delta <- x$weight-prior
  moved <- sprintf("%.11g",x$weight)!=sprintf("%.11g",prior)
  changes[[tag]] <- data.frame(table=tag,x[moved,keys],first=prior[moved],
         ordered=x$weight[moved],change=delta[moved],row.names=NULL)
  cat(tag,"maximum shift",max(abs(delta)),"printed changes at 11 digits",sum(moved),"\n")
  ev[[tag]] <- compare_tables(a,original,tag,keys)
}
write_precise(dplyr::bind_rows(changes),"verification/external/iterations/59/weights/55b2_changes.tsv.gz")
save_comparison(do.call(rbind,ev),"verification/external/iterations/59/weights/55b2.tsv")
