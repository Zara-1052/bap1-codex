# 56_cortex/section_56cx03_age_interaction.R
# Does the genotype difference in cortical strand preference grow between birth and P39?
# Unit: a within-assignment difference between the two cross-sectional genotype effects.
# Inputs: 56cx02 design, 19 chromosome matrices and direct strand totals.
# Outputs: 56_cortex/tables/cortical_{splits,effects,omissions}.tsv.gz.
# Working directory: research/R
# Rscript 56_cortex/section_56cx03_age_interaction.R

suppressPackageStartupMessages(library(dplyr))
source("56_cortex/cortical_effects.R")
design <- read_cortex_table("design")
raw <- read_cortex_table("numerators")
gram <- readRDS(file.path(cortex_tables,"cortical_gram.rds"))

# 1. Inspect the four measured slopes at cortical gains. A negative
# interaction means that cKO minus control is more negative at P39.
first <- filter(design,group=="gain",split==11,rule=="paired1",tissue=="cortex")
values <- fit_cortical(gram[,,first$index+1L],4L)
contrasts <- age_by_knockout(values$A)
print(head(contrasts))
cat(sum(first$sites),"sites under screen 11\n")

# 2. Use the same chromosome omission for all outcomes. The four
# orientation subsets may have different numbers of sites in a covered
# window. For them only the site denominator changes after orientation.
data <- bind_rows(design,raw)
calculations <- split(data,do.call(paste,data[cortical_key]))
omissions <- bind_rows(lapply(calculations,estimate_cortex,gram=gram))
splits <- omissions %>% select(all_of(cortex_columns),split,value,sites,covered_windows_before_orientation)
stopifnot(!anyDuplicated(splits[c(cortex_columns,"split")]))
write_precise(splits,file.path(cortex_tables,"cortical_splits.tsv.gz"))
write_precise(omissions,file.path(cortex_tables,"cortical_omissions.tsv.gz"))

# 3. Average over the four disjoint-control assignments. They reuse
# libraries and sites. The intervals describe variation over the
# sampled genome and hold the observed animals fixed.
by_outcome <- split(omissions,do.call(paste,omissions[cortex_columns]))
results <- bind_rows(lapply(by_outcome,summarize_cortex))
print(results %>% filter(group=="gain",rule=="paired1",metric %in% c("A","mean"),
    contrast %in% c("early_effect","late_effect","interaction")) %>% select(tissue,metric,contrast,value,lo,hi))
write_precise(results,file.path(cortex_tables,"cortical_effects.tsv.gz"))
cat(nrow(splits),"split observations and",nrow(results),"effects saved in",cortex_tables,"\n")
