# Rscript verification/external/check_45mn.R
# The source used 11-digit exports. Compare assignments and permutation
# tails exactly. Accumulation of weights in a large stratum may introduce
# small absolute cancellation in means or their chromosome omissions.
source("verification/core/compare.R")
tables <- "45_acquisition/tables"
ref <- "../investigations/acquisition/results"
data.table::setDTthreads(2L)
keys <- list(exchange="contrast",exchange_assignments="assignment",
  exchange_splits=c("assignment","group","split"),balance_age=c("model","arm","reference","measure"),
  balance_age_splits=c("model","arm","reference","early","late","omitted"),
  balance_age_support=c("early","late","model","arm"))
checks <- list()
for (name in names(keys)) {
  file <- paste0(name,if (endsWith(name,"splits")) ".tsv.gz" else ".tsv")
  load <- function(root) data.table::fread(file.path(root,file),sep="\t",na.strings="NA",
    colClasses=if (name=="exchange_assignments") c(swapped="character") else NULL,data.table=FALSE)
  x <- load(tables)
  y <- load(ref)
  stopifnot(!anyDuplicated(x[keys[[name]]]),!anyDuplicated(y[keys[[name]]]))
  discrete <- c(keys[[name]],"swapped","n","n_as_extreme","matched","before","mass","strata",
                "p_abs","p_upper","p_lower")
  if (name=="balance_age_splits") discrete <- setdiff(discrete,"n")
  checks[[name]] <- compare_tables(x,y,name,keys[[name]],setdiff(names(y),discrete),
                                   atol=2e-10,rtol=5.1e-11)
}
save_comparison(do.call(rbind,checks),"verification/external/45mn.tsv")
