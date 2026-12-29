# 53_sequence/section_53k_direct_contrasts.R
# Is a sequence slope different in two genomic populations on the same samples?
# Unit: difference between two coefficients estimated on the same pool and chromosome omission.
# Inputs: 53j laboratory coefficients and 01a pool labels.
# Outputs: 53_sequence/tables/lab_contrasts.tsv.gz
# Working directory: research/R
# Rscript 53_sequence/section_53k_direct_contrasts.R

suppressPackageStartupMessages(library(dplyr))
source("53_sequence/sequence_effects.R")
tables <- "53_sequence/tables"
pools <- dna_pools()
fitted <- readRDS(file.path(tables,"lab_coefficients.rds"))
groups <- data.frame(
  first=c("ub_gain","ub_loss","ub_gain","ac_loss","ring_gain","atac_loss","P20_high",
      "gain","gain","loss","gain_both","loss_both","gain_ac_loss","loss_ac_loss",
      "loss_ac_loss","loss_ac","gain_both","gain_both","gain_k4","loss_k4"),
  other=c("ub_other","ub_other","ub_loss","ac_gain","ring_other","atac_gain","P20_low",
      "loss","stable","stable","gain_neither","loss_neither","gain_ac","loss_ac",
      "gain_ac_loss","gain_ac","loss_both","loss_ac_loss","gain_ring","loss_ring"))
data.table::setDTthreads(1L)

# 1. A direct contrast retains covariance. Comparing the separate
# confidence limits would ignore shared animals and genomic locations.
compare <- function(first,other) {
  left <- fitted[[paste("lab primary all",first)]]
  right <- fitted[[paste("lab primary all",other)]]
  stopifnot(identical(dimnames(left$coefficient),dimnames(right$coefficient)),
            min(left$prefix$cells_min,right$prefix$cells_min)>=200)
  counts <- right$prefix[setdiff(names(right$prefix),identity_terms)]
  names(counts) <- paste0("other_",names(counts))
  prefix <- data.frame(left$prefix[identity_terms],other,left$prefix[setdiff(names(left$prefix),identity_terms)],counts)
  report_lab(prefix,left$coefficient-right$coefficient,pools)$effects
}
normal <- compare("gain","loss")
print(normal %>% filter(model=="common",effect=="adult",outcome=="H") %>%
          select(group,other,feature,value,lo,hi,pool_lo,pool_hi))

# 2. Keep the declared direction for all twenty comparisons. Overlap
# is possible between different marker groups such as K4 and RING1B.
comparisons <- bind_rows(Map(compare,groups$first,groups$other))
write_precise(comparisons,file.path(tables,"lab_contrasts.tsv.gz"))
cat("Saved",nrow(comparisons),"coefficient contrasts from",nrow(groups),"group pairs\n")
