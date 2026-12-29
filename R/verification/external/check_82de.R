# Rscript verification/external/check_82de.R
# Require all optimized weights, numerical iterations, labels and design
# fields exactly. Diagnostic matrix reductions may differ by 1e-10 and
# 1e-13 relative. Earlier weights use an R sum instead of pandas group
# reduction. Allow 1e-16 for their final normalization only.
source("verification/core/compare.R")
source("82_spatial_matches/matched_weights.R")
old <- "../investigations/discordance/results"
replay <- "verification/external/iterations/82/outcomes"
data.table::setDTthreads(1L)
tests <- list()
for (name in c("checks","terms","w")) {
  x <- balance_results(name)
  y <- read_parquet(file.path(old,paste0("balance_",name,".parquet")))
  numeric <- if (name=="checks") setdiff(names(x),c(allocation_keys,"n","iterations")) else character()
  tests[[name]] <- compare_tables(x,y,name,NULL,numeric,1e-10,1e-13)
  if (name=="w") {
    stopifnot(all(x$w>=0))
    i <- which(x$mask=="main" & x$spec=="group" & x$model=="control" & x$rot==0 & x$fold==0)
    first <- read.delim(file.path(match_tables,"first_weights.tsv"))
    stopifnot(all(x$w[i]==first$weight[match(x$row[i],first$row)]))
  }
}
t <- read_tsv(file.path(old,"held_summary.tsv"))
key <- c(model_keys,"group")
tests$held <- compare_tables(file.path(match_tables,"held_summary.tsv"),t,"held",key,
                       setdiff(names(t),key),1e-10,1e-13)
y <- read_parquet(file.path(replay,"matched.parquet"))
x <- readRDS(file.path(match_tables,"earlier_weights.rds"))
tests$earlier <- compare_tables(x,y,"earlier",NULL,"w",1e-16)
save_comparison(do.call(rbind,tests),"verification/external/82de.tsv")
