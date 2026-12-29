# 45_acquisition/section_45ag_history_intervals.R
# How much of the loss-minus-gain contrast is shared with other normal measurements?
# Unit: a model and outcome averaged over eight held-out comparisons.
# Inputs: 45af chromosome omissions, balance and support information.
# Outputs: 45_acquisition/tables/{history_adjustments.tsv.gz,history_primary.tsv}
# Working directory: research/R
# Rscript 45_acquisition/section_45ag_history_intervals.R

suppressPackageStartupMessages(library(dplyr))
source("45_acquisition/genomic_intervals.R")
source("shared/precision.R")
tables <- "45_acquisition/tables"
omissions <- readRDS(file.path(tables,"history_omissions.rds"))
support <- read.delim(file.path(tables,"history_support.tsv"))
keys <- omissions$keys
stopifnot(length(omissions$values)==nrow(keys),!anyDuplicated(keys))
print(count(support,study,status))

# 1. The two test sexes and four ways of exchanging the age-specific
# controls have overlapping regions. Repeat their average with one
# chromosome removed at a time and report the observed range by split.
groups <- split(seq_len(nrow(keys)),paste(keys$study,keys$model,keys$group))
summarize_history <- function(rows) {
  values <- omissions$values[rows]
  stopifnot(length(rows)==8L,length(unique(lapply(values,colnames)))==1L)
  effects <- genomic_interval(Reduce("+",values)/8)
  full <- do.call(rbind,lapply(values,function(x) x[1, ]))
  data.frame(keys[rows[1],c("study","model","group")],effects,
     smallest=apply(full,2,min),largest=apply(full,2,max),row.names=NULL)
}
estimates <- bind_rows(lapply(groups,summarize_history))
write_precise(estimates,file.path(tables,"history_adjustments.tsv.gz"))

# 2. The lowest effective arm size shows how much support is lost.
# Changes in the target population accompany changes in adjustment.
# Conditioning on mutant chromatin can also condition on mediators.
quality <- support %>% group_by(study,model) %>%
  summarise(smallest_effective=min(ess_case,ess_control),unsteady=sum(status!="supported"),
            .groups="drop")
primary <- estimates %>% filter(group=="difference",measure=="total_adult") %>%
  left_join(quality,by=c("study","model"),relationship="one-to-one") %>%
  arrange(study,match(model,unique(support$model)))
print(primary %>% select(study,model,value,lo,hi,smallest_effective,unsteady))
write_precise(primary,file.path(tables,"history_primary.tsv"))
cat(nrow(estimates),"estimates saved in",tables,"\n")
