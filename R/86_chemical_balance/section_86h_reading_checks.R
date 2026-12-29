# 86_chemical_balance/section_86h_reading_checks.R
# What changes when a comparison is reversed or an effect threshold is applied?
# Unit: a fixed comparison at a core or one 5-versus-5 RNA reanalysis.
# Inputs: 84b matched DNA profiles, 10f equal-size RNA tests.
# Outputs: 86_chemical_balance/tables/{core_reversal,RNA_thresholds}.tsv
# Working directory: research/R
# Rscript 86_chemical_balance/section_86h_reading_checks.R

suppressPackageStartupMessages(library(dplyr))
source("86_chemical_balance/pool_changes.R")
effects <- read.delim("84_spatial_recount/tables/recount.tsv")
rna <- read.delim("10_rna/equal_samples/equal_n.tsv")
endpoints <- c("adult_T","adult_M","adult_H","adult_share")

# 1. The developmental profile subtracts KR from Ac. Reverse the
# earlier contrast including both interval endpoints, not just the mean.
core <- effects %>% filter(design=="raw_U",zone=="core",outcome %in% endpoints)
a <- filter(core,comparison=="Ac")
k <- filter(core,comparison=="KR")
d <- filter(core,comparison=="KR_vs_Ac")
stopifnot(identical(d$outcome,a$outcome),identical(d$outcome,k$outcome))
reversed <- data.frame(outcome=d$outcome,KR=k$effect,Ac=a$effect,Ac_minus_KR= -d$effect,
    genome_lo= -d$genome_hi,genome_hi= -d$genome_lo,pool_lo= -d$pool_hi,pool_hi= -d$pool_lo)
stopifnot(max(abs(reversed$Ac_minus_KR-(reversed$Ac-reversed$KR)))<1e-10)
print(reversed)
write_precise(reversed,file.path(chemistry_tables,"core_reversal.tsv"))

# 2. Equal sample counts do not fix the calling rule. Keep adjusted
# significance, filtering by estimated size, and testing a nonzero
# minimum effect separate. The 21 adult subsets overlap.
matched <- rna %>% filter(model=="adjusted",per_group==5)
early <- matched %>% filter(id=="early") %>% select(scope,criterion,early=n)
adult <- matched %>% filter(startsWith(id,"adult_"))
summary <- adult %>% group_by(scope,criterion) %>%
    summarise(subsets=n(),low=min(n),middle=median(n),high=max(n),.groups="drop") %>%
    left_join(early,by=c("scope","criterion"),relationship="one-to-one")
higher <- adult %>% left_join(early,by=c("scope","criterion"),relationship="many-to-one") %>%
     group_by(scope,criterion) %>% summarise(higher=sum(n>early),.groups="drop")
summary <- left_join(summary,higher,by=c("scope","criterion"),relationship="one-to-one")
stopifnot(all(summary$subsets==21L),!anyNA(summary))
print(summary)
write_precise(summary,file.path(chemistry_tables,"RNA_thresholds.tsv"))
cat(nrow(reversed),"chemical outcomes and",nrow(summary),"RNA comparisons in",chemistry_tables,"\n")
