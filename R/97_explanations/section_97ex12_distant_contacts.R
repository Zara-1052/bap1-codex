# 97_explanations/section_97ex12_distant_contacts.R
# Did every mutant have lower distant contact preference, and where was DNA measured?
# Unit    One Hi-C library at a given separation, then one 25 kb window.
# Inputs  97d05 observed and conditional counts and 97d07 eligibility,
#         97ex11 full regional estimates and masks.
# Outputs 97_explanations/tables/contact_{preferences,windows,changes}.tsv.
# From research/R in mariner_env run   Rscript 97_explanations/section_97ex12_distant_contacts.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "97_explanations/tables"
source_tables <- "97_contact_discussion/tables"
counts <- read.delim(file.path(source_tables,"contact_libraries.tsv"))
strong <- read.delim(file.path(source_tables,"strong_DNA.tsv"))
regional <- read.delim(file.path(out,"regional_data.tsv.gz"))
key <- c("chrom","start","end")
distance <- c("long","trans")

# 1. The 97d05 selection uses the top 0.5% of eligible adult control
# H3K27me3 windows. Conditional counts preserve endpoint opportunities
# by distance for cis, and by partner chromosome for trans. Count all
# pairs, including zero pixels. A ratio of one equals that expectation.
distant <- counts %>% filter(band %in% distance) %>%
   mutate(preference=observed/conditional)
stopifnot(!anyDuplicated(distant[c("sample","band")]),all(is.finite(distant$preference)))
print(filter(distant,age=="P13",band=="long") %>%
       dplyr::select(sample,pairs,observed,conditional,preference))
# 2. Compute the percent change from the difference of log means,
# so each library contributes equally. Compare extrema separately.
preferences <- distant %>% group_by(age,band) %>%
  summarise(controls=sum(genotype=="ctrl"),mutants=sum(genotype=="mut"),pairs=unique(pairs),
     ctrl_log2=mean(log2(preference[genotype=="ctrl"])),mut_log2=mean(log2(preference[genotype=="mut"])),
     lowest_control=min(preference[genotype=="ctrl"]),highest_mutant=max(preference[genotype=="mut"]),
     pct=100*(2^(mut_log2-ctrl_log2)-1),separated=highest_mutant<lowest_control,.groups="drop")
print(as.data.frame(preferences))
write_precise(preferences,file.path(out,"contact_preferences.tsv"))

# 3. Contact and DNA eligibility are different. A full-width key keeps
# the reason for each missing or masked entry where the assays meet.
windows <- strong %>% dplyr::select(all_of(key),percentile,eligible_bins,exact_n,reason) %>%
   left_join(regional[c(key,"eligible","adult_T","adult_share")],by=key,relationship="one-to-one")
stopifnot(all((windows$reason=="eligible")==coalesce(windows$eligible,FALSE)))
print(filter(windows,reason!="eligible"))
included <- filter(windows,reason=="eligible")
changes <- data.frame(selected=nrow(windows),measured=nrow(included),positive=sum(included$adult_T>0),
              total=mean(included$adult_T),share=mean(included$adult_share))
print(changes)
write_precise(windows,file.path(out,"contact_windows.tsv"))
write_precise(changes,file.path(out,"contact_changes.tsv"))
cat("Saved four distant contrasts and matched DNA eligibility in",out,"\n")
