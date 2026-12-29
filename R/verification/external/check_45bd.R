# Rscript verification/external/check_45bd.R
# Source chromosome sums have 12 significant digits, split outputs 10,
# shortfall pools 11. Account for integer counts directly and allow
# cancellation in weighted sums and jackknife intervals. Retain tight
# absolute checks near zero. Omitted rows and missing tails must match.
source("verification/core/compare.R")
tables <- "45_acquisition/tables"
original <- "../investigations/acquisition/results"
data.table::setDTthreads(2L)
key <- c("panel","group","unit")
members <- c("tiles","dyads","stretches")
thresholds <- c("adult_down5","adult_up5","interaction_down5","interaction_up5",
                "normal_down5","normal_up5","separated5","negative5")
keys <- list(trajectory_chrom=c(key,"early","late","chrom"),trajectory_splits=c(key,"early","late"),
             trajectory=c(key,"other","measure"),shortfall=c(key,"measure"),
             shortfall_pools=c("group","stage","sex","held","ctrl","mut"),
             shortfall_contribution=c("panel","denom","group","measure"))
ev <- list()
for (tag in names(keys)) {
  file <- paste0(tag,if (startsWith(tag,"trajectory")) ".tsv.gz" else ".tsv")
  x <- read_tsv(file.path(tables,file))
  y <- read_tsv(file.path(original,file))
  stopifnot(!anyDuplicated(x[keys[[tag]]]),!anyDuplicated(y[keys[[tag]]]))
  if (tag=="trajectory_chrom") {
    select <- c(keys[[tag]],thresholds)
    ev$events <- compare_tables(x[x$unit=="tiles",select],y[y$unit=="tiles",select],"discrete",keys[[tag]])
  }
  exact <- c(keys[[tag]],members,grep("^(n_|(tiles|dyads|stretches)_)",names(y),value=TRUE))
  decimal <- setdiff(names(y),exact)
  ev[[tag]] <- compare_tables(x,y,tag,keys[[tag]],decimal,
      atol=if (tag=="trajectory_chrom") 2e-7 else 2e-10,
      rtol=switch(tag,trajectory_chrom=5.1e-12,shortfall_pools=5.1e-11,5.1e-10))
  if ("lo" %in% names(y)) {
    x$interval <- sign(x$lo)+sign(x$hi)
    y$interval <- sign(y$lo)+sign(y$hi)
    fields <- c(keys[[tag]],"interval")
    ev[[paste0(tag,"_interval")]] <- compare_tables(x[fields],y[fields],paste0(tag,"_interval"),keys[[tag]])
  }
}
save_comparison(do.call(rbind,ev),"verification/external/45bd.tsv")
