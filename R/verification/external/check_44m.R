# Rscript verification/external/check_44m.R
# Release ten significant digits. Accumulate within 2e-10 absolute
# for weighted logs and regression arithmetic. Test exact allocation
# counts, direction, interval and testing decisions separately.
source("verification/core/compare.R")
tables <- "44_valleys/tables"
original <- "../investigations/valleys/results"
key <- c("assay","model","window","filter","statistic")
library_key <- c(key,"sample","gt","collection")
keys <- list(splits=c(library_key,"early","late"),libraries=library_key,effects=key)
ev <- list()
for (family in c("base","me1")) for (kind in names(keys)) {
  file <- paste0(family,"_raw_",kind,".tsv.gz")
  x <- read_tsv(file.path(tables,file))
  y <- read_tsv(file.path(original,file))
  exact <- c(keys[[kind]],"n","n_ctrl","n_mut","n_perm")
  decimal <- setdiff(names(y),exact)
  if (kind=="effects") {
    for (field in c("lo","hi","delta","min_pair","max_pair")) {
      x[[paste0(field,"_sign")]] <- sign(x[[field]])
      y[[paste0(field,"_sign")]] <- sign(y[[field]])
    }
    for (field in c("p","p_perm")) {
      x[[paste0(field,"_call")]] <- x[[field]]<.05
      y[[paste0(field,"_call")]] <- y[[field]]<.05
    }
    stopifnot(all(round(x$p_perm*x$n_perm)==round(y$p_perm*y$n_perm),na.rm=TRUE))
  }
  stopifnot(!anyDuplicated(x[keys[[kind]]]),!anyDuplicated(y[keys[[kind]]]))
  ev[[file]] <- compare_tables(x,y,file,keys[[kind]],decimal,atol=2e-10,rtol=5.1e-10)
}
save_comparison(do.call(rbind,ev),"verification/external/44m.tsv")
