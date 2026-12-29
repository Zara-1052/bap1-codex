# Rscript verification/external/check_82h.R
# Match every selected weight exactly. Hold log summaries, intervals
# and effective counts to 1e-9, as in the primary analysis.
source("verification/core/compare.R")
source("82_spatial_matches/matched_weights.R")
old <- "../investigations/discordance/results"
replay <- "verification/external/iterations/82/controls"
data.table::setDTthreads(1L)
tests <- list()
for (name in c("cac_weights","cac_balance","cac_balanced_effects")) {
  y <- read_parquet(file.path(replay,paste0(name,".parquet")))
  if (name=="cac_weights") {
    x <- readRDS(file.path(match_tables,"cac_weights.rds"))
    ref <- read_parquet(file.path(old,paste0(name,".parquet")))
    key <- c(allocation_keys,"row")
    continuous <- character()
  } else {
    x <- read_tsv(file.path(match_tables,paste0(name,".tsv.gz")))
    ref <- read_tsv(file.path(old,paste0(name,".tsv.gz")))
    key <- if (name=="cac_balance") allocation_keys else c(model_keys,"comparison","zone","outcome")
    continuous <- setdiff(names(y),c(key,"n"))
  }
  tests[[name]] <- compare_tables(x,y,name,key,continuous,1e-9)
  tests[[paste(name,"release")]] <- compare_tables(x,ref,paste(name,"release"),key,continuous,1e-9)
  if (name=="cac_balanced_effects") {
    i <- match(do.call(paste,x[key]),do.call(paste,y[key]))
    for (column in continuous) {
      stopifnot(identical(is.na(x[[column]]),is.na(y[[column]][i])),
        all(sign(x[[column]])==sign(y[[column]][i]),na.rm=TRUE))
    }
  }
}
save_comparison(do.call(rbind,tests),"verification/external/82h.tsv")
