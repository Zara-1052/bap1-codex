# 86_chemical_balance/section_86d_select_then_test.R
# When higher 5mCG and lower 5hmCG select intervals, do both directions recur?
# Unit: one interval in a held batch or sex after selection on the other.
# Inputs: 86a individual chemistry and 86b eligible groups.
# Outputs: 86_chemical_balance/tables/{composition_splits.tsv,
#          split_members.rds,split_thresholds.tsv}
# Working directory: research/R
# Rscript 86_chemical_balance/section_86d_select_then_test.R

suppressPackageStartupMessages(library(dplyr))
source("86_chemical_balance/interval_groups.R")
members <- readRDS(file.path(chemistry_tables,"groups.rds"))
panels <- list(genes=read_chemistry("genes"),peaks=read_chemistry("peaks"))
populations <- c("all_clean","Up","Down","Invariant","long_clear","long","short")
screening <- list(batch=list(c(0L,2L),c(1L,3L)),sex=list(c(0L,1L),c(2L,3L)))
limits <- c(0,1)
data.table::setDTthreads(1L)

# 1. Use only the first batch to choose genes, requiring both strict
# directions. A tie fails. The second batch supplies all quantities
# used to characterize the selected observations.
gene <- panels$genes
d <- gene[match(members[["genes all_clean"]],gene$row_id), ]
training <- observed_changes(d,c(0L,2L))
choose <- training$M>0 & training$H<0
held <- observed_changes(d[choose, ],c(1L,3L))
print(head(data.frame(gene_id=d$gene_id[choose],screen_M=training$M[choose],screen_H=training$H[choose],
                      measured_M=held$M,measured_H=held$H,amount=held$amount,composition=held$composition)))
cat(sum(choose),"selected,",sum(held$M>0 & held$H<0),"repeated in the held batch\n")

# 2. For each held set require the same membership when evaluating
# every component. An effect beyond one point uses a strict inequality.
held_summary <- function(selected,test) {
  observations <- observed_changes(selected,test)
  joint <- sum(observations$M>0 & observations$H<0)
  bind_rows(lapply(names(observations),function(label) {
    v <- observations[[label]]
    data.frame(metric=label,mean=mean(v),median=median(v),pos=sum(v>0),neg=sum(v<0),
               above1=sum(v>1),below1=sum(v< -1),still_joint=joint)
  }))
}
records <- membership <- diagnostic <- list()
for (key in names(members)) {
  codes <- strsplit(key," ",fixed=TRUE)[[1]]
  unit <- codes[1]
  group <- codes[2]
  if (!group %in% populations) next
  x <- panels[[unit]]
  x <- x[match(members[[key]],x$row_id), ]
  for (split in names(screening)) for (train in screening[[split]]) {
    test <- setdiff(0:3,train)
    values <- observed_changes(x,train)
    for (limit in limits) {
      keep <- values$M>limit & values$H< -limit
      training <- paste(train,collapse=",")
      id <- paste(unit,group,split,training,limit)
      membership[[id]] <- x$row_id[keep]
      margins <- pmin(values$M-limit,-values$H-limit)
      diagnostic[[id]] <- data.frame(unit,group,selection=split,training,minimum=limit,
                         exact_ties=sum(margins==0),nonzero_near=sum(abs(margins)<1e-10 & margins!=0))
      if (!any(keep)) stop("No usable measurements in ",id)
      measures <- held_summary(x[keep, ],test)
      records[[id]] <- data.frame(unit,group,selection=split,training,minimum=limit,n=sum(keep),
                                  tested=nrow(x),measures)
    }
  }
}
summary <- bind_rows(records)
print(summary %>% filter(selection=="batch",minimum==0,group %in% c("all_clean","Up"),
                          metric %in% c("M","H","T","amount","composition")) %>%
      select(unit,group,training,metric,n,tested,mean,still_joint))
write_precise(summary,file.path(chemistry_tables,"composition_splits.tsv"))
saveRDS(membership,file.path(chemistry_tables,"split_members.rds"))
write_precise(bind_rows(diagnostic),file.path(chemistry_tables,"split_thresholds.tsv"))
cat(length(membership),"held populations and",nrow(summary),"summaries in",chemistry_tables,"\n")
