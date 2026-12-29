# Rscript verification/external/check_53abcd.R
# Each workbook version, word order, limit flag, orientation and top-list
# count must agree exactly. Allow 1e-12 for means, logs, population SDs
# and Pearson reductions, 1e-11 for subsequent standardized scores.
source("verification/core/compare.R")
source("shared/formats.R")
data.table::setDTthreads(1L)
tables <- "53_sequence/tables"
old <- "../investigations/sequence/results"
cache <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/sequence")
keys <- list(public_tables="name",dnmt_tables="name",dnmt1_tables="name",
       ratio_discrepancy="context",gao_correlations="variable",gao_preference_check=c("source","top","right"),
       titration_profiles=c("sheet","context"),maintenance_audit="context",
       scales=c("method","feature"),reference_correlations="feature")
ev <- list()
for (tag in names(keys)) {
  file <- paste0(tag,".tsv")
  y <- read_tsv(file.path(old,file))
  x <- read_tsv(file.path(tables,file))
  fields <- switch(tag,gao_correlations=names(y)[-1],gao_preference_check="avg",
      titration_profiles=c("rel_first","rel_further"),scales=c("center","sd"),
      reference_correlations=names(y)[-1],character())
  ev[[tag]] <- compare_tables(x,y,tag,keys[[tag]],fields,1e-12)
}
source_file <- Sys.glob("verification/external/iterations/53b/versions_*/raw.parquet")
measured <- read_parquet(tail(source_file,1))
oriented <- read_tsv(file.path(tables,"oriented.tsv"))
ev$raw <- compare_tables(oriented[names(measured)],measured,"oriented","context",
                      setdiff(names(measured),c("context","limit_A","limit_B","D1")),1e-12)
path <- file.path(cache,"profiles.npz")
stopifnot(digest::digest(file=path,algo="sha256")==read_tsv(file.path(old,"profile_hash.tsv"))$sha256)
y <- read_npz(path)
x <- readRDS(file.path(tables,"profiles.rds"))
stopifnot(all(x$labels==y$labels),all(x$styles==y$styles),identical(dim(x$profiles),dim(y$profiles)))
fields <- c("words","complement","risk")
ev$words <- compare_tables(as.data.frame(x[fields]),as.data.frame(y[fields]),"word_order")
for (i in seq_along(x$styles)) {
  data <- function(v) {
    z <- v$profiles[i, , ]
    colnames(z) <- v$labels
    data.frame(word=v$words,z)
  }
  ev[[x$styles[i]]] <- compare_tables(data(x),data(y),x$styles[i],"word",x$labels,1e-11)
}
save_comparison(do.call(rbind,ev),"verification/external/53abcd.tsv")
