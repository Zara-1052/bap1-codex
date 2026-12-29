# Rscript verification/external/check_77cd.R
# Apply 77b limits for percentage-point changes and effective counts.
# Paired t bounds use 2e-11 points for arithmetic and the qt/ppf
# implementations at 3 degrees of freedom. Check interval signs exact.
source("verification/core/compare.R")
source("77_matched_histories/shared_weights.R")
data.table::setDTthreads(1L)
old <- "../investigations/tet_reference/results"
replay <- "verification/external/iterations/77"
keys <- c("mode","quality","late","other")
terms <- c(keys,"source","mark")
values <- c("spatial_late","spatial_other","difference","lo","hi",paste0("pair",0:3),"pool_lo","pool_hi")
result <- list()
for (version in c("initial","primary","alternate")) {
  if (version=="initial") {
    ref <- read_parquet(file.path(replay,"prior_effects.parquet"))
    counts <- read_parquet(file.path(replay,"prior_support.parquet"))
    table <- read_tsv(file.path(history_tables,"initial_effects.tsv"))
    x <- read_tsv(file.path(history_tables,"history_primary_support.tsv"))
  } else {
    a <- paste0("history_",version,"_effects.tsv")
    b <- paste0("history_",version,"_support.tsv")
    table <- read_tsv(file.path(history_tables,a))
    x <- read_tsv(file.path(history_tables,b))
    ref <- read_tsv(file.path(old,a))
    counts <- read_tsv(file.path(old,b))
  }
  result[[version]] <- compare_tables(table,ref,paste(version,"effects"),terms,values,2e-11)
  result[[paste(version,"n")]] <- compare_tables(x,counts,paste(version,"support"),
                   c(keys,"group","window"),"effective_dyads_approx",2e-12,2e-14)
  signs <- function(x) {
    x[values] <- lapply(x[values],sign)
    x
  }
  result[[paste(version,"directions")]] <- compare_tables(signs(table),signs(ref),paste(version,"signs"),terms)
}
weights <- rbind(read_tsv(file.path(history_tables,"primary_weights.tsv.gz")),
                 read_tsv(file.path(history_tables,"alternate_weights.tsv.gz")))
result$weights <- compare_tables(weights,read_parquet(file.path(replay,"combined_weights.parquet")),
              "PC and lab weights",c(keys,"stratum","group","window","assay"),"w",2e-15,2e-14)
save_comparison(do.call(rbind,result),"verification/external/77cd.tsv")
