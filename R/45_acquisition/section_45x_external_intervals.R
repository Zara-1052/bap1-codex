# 45_acquisition/section_45x_external_intervals.R
# Which external comparisons are supported by all assignments?
# Unit: a matched tile or summit group across the required control splits.
# Inputs: 45w split estimates and fixed-weight genomic omissions.
# Outputs: 45_acquisition/tables/outside.tsv.gz and outside_support.tsv
# Working directory: research/R
# Rscript 45_acquisition/section_45x_external_intervals.R

suppressPackageStartupMessages(library(dplyr))
source("45_acquisition/genomic_intervals.R")
source("shared/precision.R")
tables <- "45_acquisition/tables"
results <- readRDS(file.path(tables,"outside_omissions.rds"))
records <- bind_rows(lapply(results,"[[","row"))
keys <- c("mode","definition","group","signal")
data.table::setDTthreads(1L)

# 1. The pilot supplies one adult test batch. In the public comparison
# both adult batches are evaluated. Matching adds separate test sexes.
key <- function(x) paste(x$mode,x$definition,x$group,x$signal,sep="/")
groups <- split(seq_len(nrow(records)),key(records))
support <- records %>% group_by(across(all_of(keys))) %>%
  summarise(n_min=min(n),n_max=max(n),all_min=min(n_initial),all_max=max(n_initial),
            splits=n(),.groups="drop") %>%
  mutate(required=if_else(startsWith(mode,"he"),if_else(startsWith(definition,"matched"),8L,4L),2L),
         complete=splits==required)
print(filter(support,!complete))
write_precise(support,file.path(tables,"outside_support.tsv"))

# 2. Subtract matched omissions before computing an interval. The
# weighted comparison uses the same balancing weights in every omission.
summarize_group <- function(meta,against,values) {
  mean <- Reduce("+",values)/length(values)
  full <- do.call(rbind,lapply(values,function(m) m[1,,drop=FALSE]))
  data.frame(meta,against,genomic_interval(mean),smallest=apply(full,2,min),
             largest=apply(full,2,max),row.names=NULL)
}
estimates <- list()
for (k in which(support$complete)) {
  current <- support[k,setdiff(names(support),c("required","complete"))]
  i <- groups[[key(current)]]
  y <- lapply(results[i],"[[","means")
  estimates[[length(estimates)+1L]] <- summarize_group(current,"",y)
  alternatives <- list()
  if (current$group=="loss") alternatives$gain <- mutate(current,group="gain")
  if (current$group=="R_gain") alternatives$R_below <- mutate(current,group="R_below")
  if (current$signal=="both") alternatives$neither <- mutate(current,signal="neither")
  for (label in names(alternatives)) {
    j <- groups[[key(alternatives[[label]])]]
    if (length(j)!=length(i)) next
    for (field in c("early","late","sex")) stopifnot(all(records[[field]][i]==records[[field]][j]))
    other <- lapply(results[j],"[[","means")
    stopifnot(identical(lapply(y,colnames),lapply(other,colnames)))
    estimates[[length(estimates)+1L]] <- summarize_group(current,label,Map("-",y,other))
  }
}
summary <- bind_rows(estimates)
print(summary %>% filter(measure=="pilot",definition %in% c("RING","matched_1","lab_tiles"),
                           signal=="all",against=="") %>% select(mode,definition,group,n_min,value,lo,hi))
print(summary %>% filter(mode=="he5",measure %in% c("T7","T_older","hmc_adult"),signal=="all",
                     definition=="lab_tiles",against=="") %>% select(group,measure,n_min,value,lo,hi))
write_precise(summary,file.path(tables,"outside.tsv.gz"))
cat(nrow(summary),"estimates and support saved in",tables,"\n")
