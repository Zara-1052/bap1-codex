# Rscript verification/external/check_77ab.R
# Exact bins, sample support and weight eligibility. Allow 2e-14
# relative roundoff on a harmonic mean and effective counts, and
# the 2e-11 point threshold for differences and chromosome endpoints.
source("verification/core/compare.R")
source("77_matched_histories/shared_weights.R")
data.table::setDTthreads(1L)
old <- "../investigations/tet_reference/results"
replay <- "verification/external/iterations/77"
results <- list()
for (kind in c("primary","alternate")) {
  name <- paste0("history_",kind,"_bins")
  rows <- readRDS(file.path(history_tables,paste0(name,".rds")))
  ref <- read_parquet(file.path(old,paste0(name,".parquet")))
  keys <- if (kind=="primary") history_keys else c(history_keys,"quality")
  results[[kind]] <- compare_tables(rows,ref,kind,keys)
}
id <- c("mode","late","other")
results$weights <- compare_tables(file.path(history_tables,"pc_weights.tsv.gz"),
      read_parquet(file.path(replay,"pc_weights.parquet")),"PC weights",
      c(id,"stratum","group","window","assay"),"w",2e-15,2e-14)
results$support <- compare_tables(file.path(history_tables,"history_support.tsv.gz"),
   file.path(old,"history_support.tsv.gz"),"six-channel counts",c(id,"group","window","channel"),
   c("min_eff","effective"),2e-12,2e-14)
keys <- c(id,"term","correction","window","mark","control")
a <- read_tsv(file.path(history_tables,"history_balance.tsv.gz"))
b <- read_tsv(file.path(old,"history_balance.tsv.gz"))
results$effects <- compare_tables(a[setdiff(names(a),"min_eff")],b[setdiff(names(b),"min_eff")],
                                   "history effects",keys,c("value","lo","hi"),2e-11)
results$eff <- compare_tables(a[c(keys,"min_eff")],b[c(keys,"min_eff")],"effect denominators",
                              keys,"min_eff",2e-12,2e-14)
stopifnot(all(b$min_eff>=50),all(a$min_eff>=50))
save_comparison(do.call(rbind,results),"verification/external/77ab.tsv")
