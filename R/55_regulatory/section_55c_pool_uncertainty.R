# 55_regulatory/section_55c_pool_uncertainty.R
# Does the separation survive across chromosomes and across observed pool pairs?
# Unit: arm or within-assignment difference, then mean over eight assignments.
# Inputs: 55b omission arrays, including the all-chromosome estimates.
# Outputs: 55_regulatory/tables/gain_quadratic_{main,pairs,others}_effects.tsv.gz
# Working directory: research/R
# Rscript 55_regulatory/section_55c_pool_uncertainty.R

suppressPackageStartupMessages(library(dplyr))
source("55_regulatory/chromatin_matches.R")
source("55_regulatory/summarize_assignments.R")
tables <- "55_regulatory/tables"
prefix <- file.path(tables,"gain_quadratic_")
fields <- c("mode","contrast","model","arm")
main <- readRDS(paste0(prefix,"main_omissions.rds"))

# 1. Each adult pair is observed twice. The variation among four means
# answers a different question from deleting each chromosome at fixed weights.
keep <- with(main$keys,mode=="core" & model=="calibrated" & arm=="difference")
adult <- main$keys[keep, ]
adult$delta <- vapply(main$values[keep],function(m) m["full","total_adult"],0)
by_pair <- adult %>% mutate(pair=paste0(test_sex,3-adult)) %>%
  group_by(pair) %>% summarise(delta=mean(delta),uses=n(),.groups="drop")
print(by_pair)
print(mean(by_pair$delta)+c(-1,1)*qt(.975,3)*sd(by_pair$delta)/2)
chromosomes <- Reduce("+",main$values[keep])/sum(keep)
print(genomic_interval(chromosomes[,"total_adult",drop=FALSE]))

# 2. Keep estimates only for complete sets of eight assignments. An
# effect in percentage points is mutant minus control within the group.
# The last arm subtracts the other group's effect from the index effect.
for (analysis in c("main","pairs","others")) {
  z <- readRDS(paste0(prefix,analysis,"_omissions.rds"))
  results <- average_assignments(z$keys,z$values,fields,endpoints)
  path <- paste0(prefix,analysis,"_effects.tsv.gz")
  write_precise(results,path)
  print(results %>% filter(arm=="difference",endpoint=="total_adult",
                            mode %in% c("core","common"),model %in% c("calibrated","full")) %>%
          select(contrast,mode,model,value,lo,hi,pool_lo,pool_hi))
  cat(nrow(results),"estimates in",path,"\n")
}
