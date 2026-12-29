# 24_offsets/section_24v_run_offsets.R
# How much does normalization change mutant versus control track totals?
# Unit is a plotted library or its input, then an experimental batch.
# Inputs are memberships from 24p and per-track summaries from 24r.
# Outputs are tables/p99_* and offsets_* for the three membership rules.
# Working directory is research/R
# Rscript 24_offsets/section_24v_run_offsets.R

library(data.table)
setDTthreads(1L)
source("24_offsets/set_offsets.R")
out <- "24_offsets/tables"
measurements <- file.path(out,"measurements")
catalogs <- c(own="sets.tsv",joint="sets_joint.tsv",proxy="sets_proxy.tsv")

# 24v.1  Follow one active-mark comparison from a library to a date ----
# The ratio of mean plotted totals is a property of the processed
# signal. An unequal ratio can appear even at constant sequencing depth.
adult_ac <- read_panel(file.path(measurements,"adult_ac.tsv"))
one_date <- adult_ac[batch=="2024-01-03" & which=="plotted"]
print(one_date[,.(track,condition,T_read,p99_lab_rule)])
ctrl <- mean(one_date[condition=="ctrl",T_read])
mut <- mean(one_date[condition=="mut",T_read])
cat("Adult H3K27ac, January 2024, log2 mutant/control",log2(mut/ctrl),"\n")
date_effects <- adult_ac[,.(offset=depth_offset(T_read,condition)),by=batch]
print(date_effects)
cat("Mean across collection dates",mean(date_effects$offset),"\n")

# 24v.2  Compare every proposed membership and its alternative denominators ----
# The original screen used a relative spread below 1%. The final
# classification in 24w asks about identical rounded percentiles and
# the spacing of reported heights. Both decisions are preserved.
for (membership in names(catalogs)) {
  groups <- fread(file.path(out,catalogs[[membership]]),colClasses="character")
  ids <- unique(groups$set_id)
  by_library <- rbindlist(lapply(file.path(measurements,paste0(ids,".tsv")),read_panel))
  setnames(by_library,"which","layer")
  by_library <- groups[,.(set_id,track,stage,mark)][by_library,on=.(set_id,track)]
  stopifnot(!anyNA(by_library$stage),!anyDuplicated(by_library,by=c("set_id","track","layer")))
  ratio_files <- file.path(measurements,paste0(ids,".ratio.tsv"))
  ratios <- rbindlist(lapply(ratio_files[file.exists(ratio_files)],fread))
  percentiles <- track_percentiles(by_library,ratios)
  offsets <- offset_table(by_library)
  print(offsets[layer=="plotted" & scheme %in% c("pooled","paired_mean","run_paired_mean"),
                  .(set_id,scheme,n_ctrl,n_mut,log2_offset,percentile_term)])
  write_precise(percentiles,file.path(out,paste0("p99_",membership,".tsv")))
  write_precise(offsets,file.path(out,paste0("offsets_",membership,".tsv")))
}
cat("Saved all percentile and offset estimates in",out,"\n")

