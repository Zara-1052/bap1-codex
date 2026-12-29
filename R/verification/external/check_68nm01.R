# Rscript verification/external/check_68nm01.R
# Numerical residuals compare two different solvers. Membership exact.
# Each gap is separately tested against the direct fit by 68nm01,
# here also check the absolute residual against 1e-10.
source("verification/core/compare.R")
root <- "68_amount/tables"
ref <- "../investigations/nanopore/results"
tests <- list()
for (type in c("observed","simulated")) {
  file <- paste0("verify_",type,".tsv")
  a <- read_tsv(file.path(root,file))
  b <- read_tsv(file.path(ref,file))
  keys <- c("kind","equal_sites","positive")
  errors <- c("max_gap","max_gap_weighted")
  stopifnot(max(a[errors])<1e-10,max(b[errors])<1e-10)
  tests[[type]] <- compare_tables(a,b,type,keys,errors,1e-10)
}
save_comparison(do.call(rbind,tests),"verification/external/68nm01.tsv")
