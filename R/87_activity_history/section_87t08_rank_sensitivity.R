# 87_activity_history/section_87t08_rank_sensitivity.R
# Do the normal groups depend on the log offset or the number of strata?
# Unit: an atlas site under each of 27 score definitions, then an acetylation library.
# Inputs: 37r1 normal scores, 87t02 counts, 87t04 labels and 87t06 reference groups.
# Outputs: tables/alternative_groups.rds and group_sensitivity_raw.tsv.
# Working directory: research/R
# Rscript 87_activity_history/section_87t08_rank_sensitivity.R

suppressPackageStartupMessages(library(dplyr))
source("87_activity_history/history_counts.R")
source("87_activity_history/history_ratios.R")
scores <- read.delim("37_nuclear/tables/normal_lineage_scores_10g.tsv.gz")
samples <- read.delim(file.path(history_tables,"ac_samples.tsv"))
reference <- load_history("reference_selection")
atlas <- load_history("matrix") %>% filter(panel=="lineage")
stopifnot(all(scores$source_index==atlas$source_index),all(scores$center==atlas$center))
counts <- as.matrix(atlas[samples$sample])

# 1. P14 deciles are fixed. Change the offset in the P10 to P20
# log ratio, select the corresponding Frank P7 to P60 score and
# re-rank within 5, 10 or 20 subdivisions of each P14 decile.
choices <- tidyr::expand_grid(zhao_pseudocount=c(.01,.05,.25),
                             frank_score=c("Frank_pc05","Frank","Frank_pc25"),
                             n_strata_given=c(5,10,20))
make_groups <- function(i) {
  offset <- choices$zhao_pseudocount[i]
  strata <- choices$n_strata_given[i]
  zhao <- log2((scores$d14+offset)/(scores$d4+offset))
  frank <- scores[[choices$frank_score[i]]]
  data.frame(Frank=conditional_history(frank,zhao,scores$mid_bin,strata)$group,
             Zhao=conditional_history(zhao,frank,scores$mid_bin,strata)$group)
}
alternative <- lapply(seq_len(nrow(choices)),make_groups)
primary <- with(choices,which(zhao_pseudocount==.05 & frank_score=="Frank" & n_strata_given==10))
baseline <- alternative[[primary]]
print(table(reference$Frank$group,baseline$Frank))
print(table(reference$Zhao$group,baseline$Zhao))
saveRDS(list(keys=scores[c("source_index","chrom","center")],choices=choices,
             alternative=alternative),file.path(history_tables,"alternative_groups.rds"))

# 2. Recompute the two unweighted mean ratios inside each library.
# The reference audit varied membership without refitting the overlap
# model. Both transitions out of a tail and changes in tail size matter.
raw_ratio <- function(group) log2(colMeans(counts[group==1,])/colMeans(counts[group== -1,]))
sensitivity <- bind_rows(lapply(seq_along(alternative),function(i) {
  g <- alternative[[i]]
  direct <- raw_ratio(g$Frank)-raw_ratio(g$Zhao)
  fit <- age_effects(direct,samples) %>% filter(adjust=="collection") %>%
    select(term,delta,lo,hi)
  data.frame(choices[rep(i,nrow(fit)),],fit,
      n_frank_high=sum(g$Frank==1),n_zhao_high=sum(g$Zhao==1),
      high_retained_Frank=mean(g$Frank[baseline$Frank==1]==1),
      high_retained_Zhao=mean(g$Zhao[baseline$Zhao==1]==1),
      low_retained_Frank=mean(g$Frank[baseline$Frank== -1]== -1),
      low_retained_Zhao=mean(g$Zhao[baseline$Zhao== -1]== -1))
}))
print(filter(sensitivity,term=="adult") %>% select(zhao_pseudocount,frank_score,n_strata_given,
            delta,hi,high_retained_Frank,high_retained_Zhao))
write_precise(sensitivity,file.path(history_tables,"group_sensitivity_raw.tsv"))
cat("Saved",length(alternative),"assignments and",nrow(sensitivity),"effects in",history_tables,"\n")
