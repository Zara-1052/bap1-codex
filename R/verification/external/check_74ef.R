# Rscript verification/external/check_74ef.R
# 2e-10 points is the direct estimator tolerance in 74c/d. Library
# sums permit the 74b accumulator allowance. All counts exact before
# converting the single and conflict fields to percentages.
source("verification/core/compare.R")
source("74_tet_reads/common_positions.R")
old <- "../investigations/tet_reference/results"
data.table::setDTthreads(1L)
recount <- read_tsv(file.path(direct_tables,"direct_checks.tsv"))
results <- list()
results$independent <- compare_tables(recount,file.path(old,"direct_checks.tsv"),"independent recount",
   c("mode","window","support","mark"),c("reported","recomputed","error"),2e-10)
print(recount[which.max(recount$error), ])
stopifnot(max(recount$error)<2e-10)
grouped <- read_tsv(file.path(direct_tables,"library_bias.tsv"))
chrom <- read_tsv(file.path(direct_tables,"library_bias_by_chrom.tsv.gz"))
keys <- c("label","mode","group","window")
continuous <- c("empirical_m","empirical_s","empirical_h","projected","one_read","published_h")
for (key in c("TK","WT1","WT2")) {
  result <- grouped[grouped$label==key, ]
  ref <- read_tsv(file.path(old,paste0(key,"_bias.tsv")))
  results[[key]] <- compare_tables(result,ref,paste(key,"clipping"),keys,
       c(continuous,"projection_bias","negative","single_both"),2e-10)
  results[[paste(key,"chr")]] <- compare_tables(chrom[chrom$label==key, ],
       file.path(old,paste0(key,"_bias_by_chrom.tsv.gz")),paste(key,"chromosome"),
       c(keys,"chrom"),continuous,2e-10,3e-13)
}
save_comparison(do.call(rbind,results),"verification/external/74ef.tsv")
