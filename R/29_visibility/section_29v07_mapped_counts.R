# 29_visibility/section_29v07_mapped_counts.R
# How many eligible adult H3K27me3 fragments change placement at each comparison window?
# Unit    one spot per assay profile, then one summed count per site, side or gene region
# Inputs  29v05 completed spot tables, the 29v06 rules, 27f mask runs and 29w03 windows
# Outputs 29_visibility/tables/ adult_counts, mask_adult_* and mask_pilot_* outcomes and counts
# From research/R in mariner_env run
# Rscript 29_visibility/section_29v07_mapped_counts.R

library(data.table)
setDTthreads(1L)
source("29_visibility/fragment_visibility.R")
samples <- fread(file.path(out,"mapping_receipts.tsv"))[stage=="adult"]
layout <- visibility_windows()
mask <- added_mask()
dest <- file.path(out,"adult_counts")
dir.create(dest,recursive=TRUE,showWarnings=FALSE)
stopifnot(nrow(samples)==8L,all(samples$condition==rep(c("ctrl","mut"),4L)))

# 29v07.1  Start with the original first adult profile ----
# The 5,000-pair probe tested classification. The separately
# reported single-library pilot here uses its complete two-million
# spot selection, including every surviving filtered spot.
measure_library <- function(sample) {
  id <- sample$run
  pairs <- read_paired_spots(id)
  z <- paired_placements(pairs,mask)
  counts <- interval_totals(z$hits,layout)
  n <- vapply(z$hits,nrow,1L)
  stopifnot(n[["hard"]]==sample$hard_high,n[["full"]]==sample$full_high,
       nrow(z$blocks)==16L,nrow(counts$counts)==nrow(layout$units))
  key <- sample[,.(run,label,stage,condition,rep)]
  detail <- cbind(key,total=nrow(pairs),as.data.table(as.list(n)))
  print(detail[,.(run,total,hard,full,gained,lost,changed_full)])
  saveRDS(counts$counts,file.path(dest,paste0(id,".rds")))
  list(metrics=detail,states=cbind(z$states,key),blocks=cbind(z$blocks,key),
       recovery=cbind(z$recovery,key),proofs=data.table(run=id,checks=counts$checks,direct=sample$sha))
}
first <- measure_library(samples[1L])
print(first$recovery[reference=="full" & contact=="both_mates"])
print(first$blocks[1:3])

# 29v07.2  Compare all eight adult libraries under the same rules ----
# Sampling strata provide a check on within-run variation. Never
# count their rows as additional biological replicates.
others <- lapply(2:nrow(samples),function(i)measure_library(samples[i]))
all <- c(list(first),others)
for (field in names(first)) {
  write_precise(first[[field]],file.path(out,paste0("mask_pilot_",field,".tsv")))
  result <- rbindlist(lapply(all,"[[",field))
  write_precise(result,file.path(out,paste0("mask_adult_",field,".tsv")))
}
cat("Saved",nrow(samples),"count matrices for",nrow(layout$units),"units in",dest,"\n")
