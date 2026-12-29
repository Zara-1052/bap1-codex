# 56_mixtures/section_56mx11_pilot_contrasts.R
# Does the difference between marked regions recur in both WGBS pairs?
# Unit: one genotype comparison within a pilot batch, averaged over two P12 assignments.
# Inputs: 56mx10 mature_pilot_splits.tsv.gz.
# Outputs: 56_mixtures/tables/mature_pilot.tsv and paired_amounts.tsv.gz.
# Working directory: research/R
# Rscript 56_mixtures/section_56mx11_pilot_contrasts.R

suppressPackageStartupMessages(library(dplyr))
source("56_mixtures/pilot_amounts.R")
observations <- read.delim(file.path(mixture_folder,"mature_pilot_splits.tsv.gz"))
key <- c("mode","pair","term")
contrast_name <- "K4_RING_minus_ac_loss"

# 1. Read the two arms for the first pilot pair. The reported
# interaction between chromatin groups subtracts the ac_loss change
# from the K4_RING change. Preserve the same omission for both.
first <- observations %>% filter(mode=="shared_pilot",pair==1L,term=="WGBS")
print(select(first,group,screen,pair,term,windows,dyads,value))
d1 <- first %>% filter(group=="K4_RING") %>% arrange(screen)
d2 <- first %>% filter(group=="ac_loss") %>% arrange(screen)
stopifnot(all(d1$screen==d2$screen))
print(mean(d1$value-d2$value))

# 2. Coverage ranges belong to each arm individually. Do not attach
# one denominator to a difference of two independently sized groups.
compare_arms <- function(rows) {
  tags <- rows[1,key]
  estimates <- sizes <- list()
  for (name in pilot_arms) {
    group <- rows[rows$group==name,]
    if (nrow(group)!=2) next
    stopifnot(setequal(as.character(group$screen),pair_screens(tags$pair)))
    estimates[[name]] <- colMeans(group[deletion_fields])
    sizes[[name]] <- c(range(group$windows),range(group$dyads))
  }
  if (all(c("K4_RING","ac_loss") %in% names(estimates))) {
    estimates[[contrast_name]] <- estimates$K4_RING-estimates$ac_loss
    sizes[[contrast_name]] <- rep(NA_integer_,4)
  }
  if (!length(estimates)) return(NULL)
  x <- do.call(cbind,estimates)
  interval <- genomic_interval(x)
  n <- do.call(rbind,sizes)
  colnames(n) <- c("windows_min","windows_max","dyads_min","dyads_max")
  summary <- data.frame(tags[rep(1,ncol(x)),],group=colnames(x),estimate=interval$value,
             low=interval$lo,high=interval$hi,n,row.names=NULL)
  data.frame(summary,t(x),row.names=NULL)
}
by_pair <- split(observations,do.call(paste,observations[key]))
combined <- bind_rows(lapply(by_pair,compare_arms))
paired <- select(combined,-all_of(deletion_fields))
stopifnot(!anyDuplicated(paired[c(key,"group")]))
print(paired %>% filter(mode=="shared_pilot",group==contrast_name,term %in% c("WGBS","adult","adult_M")))
write_precise(paired,file.path(mixture_folder,"mature_pilot.tsv"))
write_precise(combined,file.path(mixture_folder,"paired_amounts.tsv.gz"))
cat(nrow(paired),"pair and arm estimates in",mixture_folder,"\n")
