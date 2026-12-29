# Rscript verification/external/check_53l.R
# Exact file identities, raw totals, sites and offsets, approximate
# arithmetic on probabilities and regression summaries to 1e-9.
source("verification/core/compare.R")
tables <- "53_sequence/tables"
old <- "../investigations/sequence/results"
data.table::setDTthreads(1L)
keys <- list(lambda_sources="path_under_repos",lambda_metrics="sample_id",
  lambda_by_pool=c("model","feature","strand","sample_id","response"),
  lambda=c("strand","model","feature","response"))
ev <- list()
for (tag in names(keys)) {
  file <- paste0(tag,if (tag=="lambda_by_pool") ".tsv.gz" else ".tsv")
  x <- read_tsv(file.path(tables,file))
  y <- read_tsv(file.path(old,file))
  stopifnot(!anyDuplicated(x[keys[[tag]]]),!anyDuplicated(y[keys[[tag]]]))
  num <- setdiff(names(y),c(keys[[tag]],"n","n_dyad","offset","batch","sex","condition","sha256",
                "raw_calls","at4_and_7","mod_at4_and_7","m_report","h_report","total_report"))
  ev[[tag]] <- compare_tables(x,y,tag,keys[[tag]],num,1e-9)
}
save_comparison(do.call(rbind,ev),"verification/external/53l.tsv")
