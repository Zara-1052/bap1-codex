# 47_progression/section_47q_early_halves.R
# Does the early pattern survive when discovery pools are withheld?
# Unit: a gene measured separately in each half of the younger samples.
# Inputs: 47o matched DNA and external scores.
# Outputs: 47_progression/tables/early_partitions.tsv, early_partition_contrasts.tsv,
# early_half_members.tsv.gz and early_half_effects.rds. Working directory: research/R
# Rscript 47_progression/section_47q_early_halves.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
source("47_progression/measurements.R")
source("47_progression/pool_uncertainty.R")
tables <- "47_progression/tables"
g <- readRDS(file.path(tables,"rankings.rds"))
dna <- readRDS(file.path(tables,"matched_dna.rds"))
stopifnot(identical(g$id,dna$id))
metrics <- c("mc","hmc","total")
references <- c("P20","P21ratio","P7ratio","P21input")
halves <- age_halves()

# 1. Split one female and one male pool per genotype into discovery
# and reserve the other two. Adult observations are reused in all
# splits. Variation across splits describes selection sensitivity.
early_effect <- function(weights) {
  change <- weights["ym",]-weights["yc",]
  vapply(dna$measurements[metrics],function(x) drop(x %*% change),numeric(nrow(g)))
}
adult <- vapply(dna$measurements[metrics],function(x) age_contrasts(x)$a,numeric(nrow(g)))
screen <- early_effect(halves[[1]][[1]])
replication <- early_effect(halves[[1]][[2]])
selected <- screen[,"mc"]< -.5 & screen[,"hmc"]>.5
test <- selected & replication[,"mc"]<0 & replication[,"hmc"]>0
print(head(data.frame(g[selected,c("name","chrom")],screen=screen[selected,],test=replication[selected,])))
cat(sum(test),"of",sum(selected),"retain both early signs in the complementary pools\n")

# 2. Set the minimum difference using only the discovery pools, then
# form fifths among those genes. Store the included and excluded IDs
# for each split, including the middle three fifths of the selected set.
summary <- members <- changes <- list()
for (split in 0:15) {
  first <- halves[[split+1]][[1]]
  second <- halves[[split+1]][[2]]
  early_indices <- paste(which(colSums(first[,1:8])>0)-1L,collapse=",")
  screen <- early_effect(first)
  replication <- early_effect(second)
  changes[[split+1L]] <- list(screen=screen,replication=replication)
  for (cut in c(0,.5,1)) {
    selected <- screen[,"mc"]< -cut & screen[,"hmc"]>cut
    groups <- data.frame(id=g$id,split,cut,selected)
    for (reference in references) {
      tails <- outer_fifths(g[[reference]],selected)
      groups[[reference]] <- ifelse(tails$high,"high",ifelse(tails$low,"low",ifelse(selected,"middle","outside")))
      for (group in c("high","low")) {
        i <- tails[[group]]
        a <- adult[i,,drop=FALSE]
        b <- replication[i,,drop=FALSE]
        rec <- data.frame(split,early_indices,cut,reference,group,n=sum(i),
             replicated_early=sum(b[,"mc"]<0 & b[,"hmc"]>0),adult_M=sum(a[,"mc"]>0 & a[,"hmc"]<0),
             adult_H=sum(a[,"mc"]<0 & a[,"hmc"]>0))
        for (mark in metrics) {
          rec[[paste0("screen_",mark)]] <- mean(screen[i,mark])
          rec[[paste0("early_",mark)]] <- mean(b[,mark])
          rec[[paste0("adult_",mark)]] <- mean(a[,mark])
        }
        summary[[paste(split,cut,reference,group)]] <- rec
      }
    }
    members[[paste(split,cut)]] <- groups
  }
}

# 3. Subtract the two fifths within the same split. A range over all
# 16 assignments is descriptive. The same libraries recur many times.
effects <- bind_rows(summary)
pairs <- effects %>% dplyr::select(split,cut,reference,group,early_mc,early_hmc,adult_mc,adult_hmc) %>%
  tidyr::pivot_wider(names_from=group,values_from=c(early_mc,early_hmc,adult_mc,adult_hmc)) %>%
  transmute(split,cut,reference,early_mc=early_mc_high-early_mc_low,early_hmc=early_hmc_high-early_hmc_low,
            adult_mc=adult_mc_high-adult_mc_low,adult_hmc=adult_hmc_high-adult_hmc_low)
print(pairs %>% filter(cut==.5) %>% group_by(reference) %>%
  summarise(across(c(adult_mc,adult_hmc),list(low=min,high=max))))
write_precise(effects,file.path(tables,"early_partitions.tsv"),9)
write_precise(pairs,file.path(tables,"early_partition_contrasts.tsv"),10)
write_precise(bind_rows(members),file.path(tables,"early_half_members.tsv.gz"))
saveRDS(list(id=g$id,early=changes,adult=adult),file.path(tables,"early_half_effects.rds"))
cat("All splits and thresholds in",tables,"\n")
