# Rscript verification/external/check_74_ids.R
# No tolerances for the keys, counts or order of any integer array.
source("verification/core/compare.R")
base <- "verification/external"
original <- file.path(base,"iterations/74")
fresh <- file.path(base,"identities_74")
keys <- list(windows=c("chrom","group","window"),strata="chrom",counts=c("chrom","mode","support"))
results <- lapply(names(keys),function(name) {
  path <- paste0(name,".tsv")
  compare_tables(file.path(fresh,path),file.path(original,path),name,keys[[name]])
})
save_comparison(do.call(rbind,results),file.path(base,"74_ids.tsv"))
