# Rscript verification/rna/check_29r10_fit.R
# Refit every unpenalized orientation model on the 29c15 measurements.
# Compare both the raw weight and the value after the old TSV parser.
library(data.table)
setDTthreads(1L)
source("29_within_rna/historical/numeric_weights.R")
archive <- "../investigations/polycomb/results"
profiles <- readRDS("29_coding/tables/profiles_initial_map30.rds")
d <- profiles$blocks
results <- list()
for (tag in c("k36","me1")) {
  expected <- nominated_pairs(d,tag,archive)
  rebuilt <- original_pairs(profiles,tag)
  stopifnot(all(expected$id==rebuilt$id),all(expected$h==rebuilt$h),all(expected$l==rebuilt$l),
            all(expected$split==rebuilt$split))
  reconstructed <- rebuilt[,.(split,weight,unrounded)]
  reconstructed[,prior:=expected$weight]
  original <- fread(file.path(archive,pair_files[[tag]]))
  if (tag=="k36") original <- original[match=="sequence" & area=="internal"] else
    original <- original[mode=="map30" & area=="internal" & match=="position"]
  reconstructed[,source_value:=original$weight]
  results[[tag]] <- reconstructed[,.(n=.N,unrounded_diff=sum(unrounded!=source_value),
      largest_raw=max(abs(unrounded-source_value)),different=sum(prior!=weight),
      largest=max(abs(prior-weight))),by=split]
  print(results[[tag]][1:min(4L,.N)])
}
final <- rbindlist(results,idcol="driver")
print(final[,.(n=sum(n),unrounded_diff=sum(unrounded_diff),largest_raw=max(largest_raw),
              different=sum(different),largest=max(largest)),by=driver])
write_precise(final,"verification/rna/29r10_weights.tsv")
