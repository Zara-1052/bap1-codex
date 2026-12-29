# Rscript verification/external/check_85ef.R
# Exact membership in each tail and counts, keyed by true site ID.
# Double correlations and sums allow 1e-10. The archive's float32
# columns were printed at shortest round-trip precision. Compare to
# the unrounded replay as well as the table restored to float32.
source("verification/core/compare.R")
source("85_window_prediction/score_windows.R")
data.table::setDTthreads(1L)
old <- "../investigations/discordance/results"
proof <- "verification/external/iterations/85/review"
tests <- list()
ids <- c("screen","test_sex","outcome")
selection <- c("population","model")
keys <- list(context_folds=c(ids,selection),context_groups=c(ids,"ub_filter","arm"),
             context_performance=c("outcome",selection),context_transfer=c(ids,"arm"))
for (name in names(keys)) {
  path <- paste0(name,".tsv")
  d <- read_tsv(file.path(window_tables,path))
  y <- read_parquet(file.path(proof,paste0(name,".parquet")))
  t <- read_tsv(file.path(old,path))
  if ("ub_filter" %in% names(t)) t$ub_filter <- as.logical(t$ub_filter)
  if (name %in% c("context_performance","context_folds"))
    for (field in c("low","high","cross_signal")) t[[field]] <- float32(t[[field]])
  exact <- c(keys[[name]],"n","per_tail","low_below5","high_above5")
  measured <- setdiff(names(d),exact)
  tests[[name]] <- compare_tables(d,y,name,keys[[name]],measured,1e-10)
  tests[[path]] <- compare_tables(d,t,path,keys[[name]],measured,1e-10)
  for (field in measured) {
    stopifnot(nrow(d)==nrow(y))
    j <- match(do.call(paste,d[keys[[name]]]),do.call(paste,y[keys[[name]]]))
    stopifnot(identical(sign(d[[field]]),sign(y[[field]][j])))
  }
}
t <- read_tsv(file.path(proof,"tails.tsv"))
members <- readRDS(file.path(window_tables,"tail_sites.rds"))
hash <- function(x) digest::digest(writeBin(as.integer(x),raw(),size=4L,endian="little"),
                                    algo="sha256",serialize=FALSE)
d <- t[c(ids,selection)]
labels <- do.call(paste,d)
stopifnot(!anyDuplicated(labels),setequal(names(members),labels))
for (side in c("low","high")) d[[side]] <- vapply(members[labels],function(p) hash(p[[side]]),"")
tests$tails <- compare_tables(d,t,"ordered tail positions",c(ids,selection))
print(colSums(read_tsv(file.path(window_tables,"tails_tied.tsv"))[c("low_tie","high_tie")]))
cat(sum(unlist(lapply(members,lengths))),"tail positions tested\n")
save_comparison(do.call(rbind,tests),"verification/external/85ef.tsv")
