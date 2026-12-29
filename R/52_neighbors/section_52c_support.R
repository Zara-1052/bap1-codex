# 52_neighbors/section_52c_support.R
# Is a high control share followed by more total modification than
# a nearby lower share? Unit: an element with at least one pair.
# Inputs: 52b chromosome terms for high and low positions.
# Outputs: 52_neighbors/tables/nearby_{support,splits,summary}.tsv.gz
# and nearby_splits.rds. Working directory: research/R
# Rscript 52_neighbors/section_52c_support.R

suppressPackageStartupMessages(library(dplyr))
source("51_dyads/positions.R")
source("52_neighbors/pair_measurements.R")
source("shared/precision.R")
tables <- "52_neighbors/tables"
sums <- readRDS(file.path(tables,"nearby_by_chr.rds"))
data.table::setDTthreads(2L)
minimum <- 30L
minimum_remaining <- 10L
keys <- c("panel","window","rule","pair")

# 1. Keep all autosomes in the omission calculation. An empty one
# contributes zero elements. A single chromosome with many observations
# may leave too few after omission, so check the minimum remaining.
arm <- function(x,role) {
  selected <- x[x$role==role,]
  stopifnot(!anyDuplicated(selected$chrom))
  fields <- c("n","pairs","gap_sum",metrics)
  out <- matrix(0,19,length(fields),dimnames=list(autosomes,fields))
  out[match(selected$chrom,autosomes),] <- as.matrix(selected[fields])
  out
}
contrast <- function(x) {
  high <- arm(x,"high")
  low <- arm(x,"low")
  stopifnot(all(high[,c("n","pairs","gap_sum")]==low[,c("n","pairs","gap_sum")]))
  n <- omit_sum(high[,"n"])
  support <- data.frame(x[1,keys],n=n[1],pairs=sum(high[,"pairs"]),
      chromosomes=sum(high[,"n"]>0),distance=sum(high[,"gap_sum"])/n[1])
  if (n[1]<minimum || min(n[-1])<minimum_remaining) return(list(support=support,estimates=NULL))
  a <- omit_sum(high[,metrics])/n
  b <- omit_sum(low[,metrics])/n
  change <- a-b
  omitted <- change[-1,,drop=FALSE]
  half <- qt(.975,18)*sqrt(18/19*colSums(sweep(omitted,2,colMeans(omitted))^2))
  v <- data.frame(support,metric=metrics,high=a[1,],low=b[1,],value=change[1,],
           lo=change[1,]-half,hi=change[1,]+half,
           omit_min=apply(omitted,2,min),omit_max=apply(omitted,2,max),row.names=NULL)
  list(support=support,estimates=v)
}
example <- filter(sums,panel=="atac_loss",window=="flank",rule=="near200",pair=="batch1")
trial <- contrast(example)
print(trial$support)
print(filter(trial$estimates,metric %in% c("WT_train_S","WT_train_share","adult_M","adult_H","adult_S")))

# 2. Retain each split and caliper. In the final table lo and hi
# denote extrema across assignments. chr_min and chr_max bracket the
# broader range including genomic uncertainty within each assignment.
groups <- group_split(group_by(sums,across(all_of(keys))))
comparisons <- lapply(groups,contrast)
support <- bind_rows(lapply(comparisons,"[[","support"))
effects <- bind_rows(lapply(comparisons,"[[","estimates"))
summary <- effects %>%
  mutate(group=if_else(startsWith(pair,"batch"),"batch","one_per_batch"),
         lower=lo,upper=hi) %>%
  group_by(panel,window,rule,group,metric) %>%
  summarise(n_min=min(n),n_max=max(n),n_splits=n(),high=mean(high),low=mean(low),
        gap=mean(value),lo=min(value),hi=max(value),chr_min=min(lower),chr_max=max(upper),.groups="drop")
print(filter(summary,group=="batch",rule=="near200",window=="flank",metric=="adult_S") %>%
   dplyr::select(panel,n_min,n_max,gap,lo,hi,chr_min,chr_max))
saveRDS(effects,file.path(tables,"nearby_splits.rds"))
write_precise(support,file.path(tables,"nearby_support.tsv.gz"))
write_precise(effects,file.path(tables,"nearby_splits.tsv.gz"),10)
write_precise(summary,file.path(tables,"nearby_summary.tsv.gz"),10)
cat(nrow(support),"support rows and",nrow(effects),"estimable responses in",tables,"\n")
