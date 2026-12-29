# 47_progression/section_47l2_rank_ties.R
# Can a difference between two equal mean ranks acquire a direction?
# Unit: gene, histone mark and timepoint.
# Inputs: 47l percentiles and historic data, 02 library manifest.
# Outputs: 47_progression/rank_ties/switch_genes.{tsv.gz,rds},
# changed_signs.tsv and comparison.tsv. Working directory: research/R
# Rscript 47_progression/section_47l2_rank_ties.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
tables <- "47_progression/tables"
corrected <- "47_progression/rank_ties"
dir.create(corrected,showWarnings=FALSE)
tracks <- read.delim("02_chromatin_signals/tables/chromatin_tracks.tsv")
observed <- readRDS(file.path(tables,"switch_genes.rds"))
ranks <- readRDS(file.path(tables,"histone_ranks.rds"))
sets <- tracks %>% filter(track %in% colnames(ranks)) %>%
  mutate(measure=paste(stage,mark,sep="_"))
stopifnot(nrow(sets)==ncol(ranks),all(is.finite(ranks)),all(observed$id %in% rownames(ranks)))

# 1. Every average rank in one library is an integer or a half-integer.
# The percentile denominator is identical in every track. Recover twice
# each rank and explicitly check that no missing values alter that scale.
twice <- ranks[observed$id,,drop=FALSE]*nrow(ranks)*2/100
stopifnot(max(abs(twice-round(twice)))<1e-9)
twice <- round(twice)

# 2. Cross-multiply the group means. A zero numerator is a true tie,
# regardless of the number of replicates per group. Keep the earlier
# representation of all nonzero values to isolate this single decision.
result <- observed
changes <- totals <- list()
for (key in unique(sets$measure)) {
  design <- filter(sets,measure==key)
  c <- design$track[design$condition=="ctrl"]
  m <- design$track[design$condition=="mut"]
  cm <- rowSums(twice[,c,drop=FALSE])
  mm <- rowSums(twice[,m,drop=FALSE])
  numerator <- length(c)*mm-length(m)*cm
  estimate <- 100*numerator/(2*nrow(ranks)*length(m)*length(c))
  old <- observed[[key]]
  stopifnot(max(abs(estimate-old))<1e-11,all(sign(estimate[estimate!=0])==sign(old[estimate!=0])))
  result[[key]][numerator==0] <- 0
  change <- old!=result[[key]]
  totals[[key]] <- data.frame(measure=key,genes=nrow(result),exact_ties=sum(numerator==0),
      changed=sum(change),removed_positive=sum(change & old>0),removed_negative=sum(change & old<0))
  if (any(change)) changes[[key]] <- data.frame(measure=key,
    result[change,c("id","name","panel","early_class")],n_ctrl=length(c),n_mut=length(m),
    twice_ctrl=cm[change],twice_mut=mm[change],historical=old[change],corrected=result[[key]][change])
}
print(bind_rows(totals))
print(bind_rows(changes) %>% count(measure,panel))
write_precise(bind_rows(changes),file.path(corrected,"changed_signs.tsv"))
write_precise(bind_rows(totals),file.path(corrected,"comparison.tsv"))
saveRDS(result,file.path(corrected,"switch_genes.rds"))
write_precise(result,file.path(corrected,"switch_genes.tsv.gz"),10)
cat("Corrected exchange in",corrected,"\n")
