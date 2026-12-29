# Rscript verification/external/check_44fg.R
# Every control assignment, status, threshold decision and support count
# is exact. Apply rounding bounds per 9 or 10 digit table, with small
# absolute allowance for averages and t-interval cancellation.
source("verification/core/compare.R")
source("shared/formats.R")
tables <- "44_valleys/tables"
original <- "../investigations/valleys/results"
data.table::setDTthreads(2L)
labels <- c("panel","activity","group","cut","layer","stratum")
roles <- c("early","late")
keys <- list(strata=c(labels,roles),strata_by_chrom=c(labels,roles,"chrom"),strata_summary=labels,
             fate_splits=c("cut",roles,"panel","group","state"),
             fate=c("cut","panel","group","state","category","reference","measure"))
ev <- list()
for (name in names(keys)) {
  file <- paste0(name,".tsv.gz")
  x <- read_tsv(file.path(tables,file))
  y <- read_tsv(file.path(original,file))
  stopifnot(!anyDuplicated(x[keys[[name]]]),!anyDuplicated(y[keys[[name]]]))
  exact <- c(keys[[name]],"n","denom","n_total","n_chr","n_early","n_25kb","n_min","n_max",
    "n_avg","n25_min","n25_max","normal_up5","normal_down5","mutant_up5","mutant_down5","down5","up5")
  decimal <- setdiff(names(y),exact)
  ev[[name]] <- compare_tables(x,y,name,keys[[name]],decimal,atol=2e-10,
                                rtol=if (name=="fate") 5.01e-9 else 5.1e-10)
}
ev$assignments <- compare_tables(readRDS(file.path(tables,"fate_assignments.rds")),
    read_parquet(file.path(original,"fate_assignments.parquet")),"assignments")
save_comparison(do.call(rbind,ev),"verification/external/44fg.tsv")
