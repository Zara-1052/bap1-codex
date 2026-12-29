# 29_position/section_29ps10_log_or_rank.R
# Do different H3K36me2 scales select the same pair inside a gene?
# Unit    a high and low block per gene under one of three response scales and 36 sample rotations
# Inputs  29ps03 initial pairs, 29ps09 positive-block profiles and common membership
# Outputs 29_position/tables/exposure/ position_scales pairs, split-specific support and example measurements
# From research/R in mariner_env run
# Rscript 29_position/section_29ps10_log_or_rank.R

library(data.table)
setDTthreads(1L)
source("29_position/scale_selection.R")
out <- scale_root
input <- readRDS(file.path(out,"positive_blocks.rds"))
original <- readRDS(paste0(pair_prefix("initial"),"positions.rds"))
plans <- k36_roles()
d <- input$d[input$common]
n <- uniqueN(d$id)

# 29ps10.1  Inspect the first nomination under each transformation ----
# Keep the sample roles fixed. In each transform, balance
# independent controls on that same measurement scale.
first <- list()
for (scale in scales) {
  values <- input$measurements[[scale]][input$common,]
  choice <- fit_scale(d,values,1L)
  first[[scale]] <- cbind(d[,.(id,name,block,ordinal)],method=scale,
        selected=choice$choice$assigned,control=choice$choice$control,checked=choice$choice$validation,
        high=seq_len(nrow(d)) %in% choice$h,low=seq_len(nrow(d)) %in% choice$l)
}
example <- rbindlist(first)
switches <- example[high==TRUE,.(positions=uniqueN(block)),by=id][positions>1L]
print(example[id==switches$id[1L] & (high | low)])
write_precise(example,file.path(out,"first_scale_example.tsv.gz"))

# 29ps10.2  Refit the orientation model after reselecting pairs ----
# The higher block is the larger mutant minus control change
# on the current scale. Ties in the ten-decimal score go to
# the first extreme in transcriptional order.
results <- list()
for (scale in scales) {
  values <- input$measurements[[scale]][input$common,]
  for (j in seq_along(plans)) {
    choice <- fit_scale(d,values,j)
    stopifnot(length(choice$h)==n,length(choice$l)==n)
    results[[length(results)+1L]] <- select_extremes(choice,d,original,scale,j)
  }
}
positions <- rbindlist(lapply(results,"[[","pairs"))
support <- rbindlist(lapply(results,"[[","support"))
print(support[,.(assignments=.N,mean_same_pair=mean(same_pair),held=mean(held),
                 positive=mean(held_fraction),tied=mean(held_tie),min_ess=min(ess)),by=method])
stopifnot(nrow(positions)==n*36L*3L,!anyDuplicated(positions,by=c("method","split","id")))
prefix <- scale_file()
write_precise(support,paste0(prefix,"support.tsv"))
write_precise(positions,paste0(prefix,"pairs.tsv.gz"))
saveRDS(positions,paste0(prefix,"pairs.rds"))
cat("Saved",nrow(positions),"nominations and weights in",out,"\n")
