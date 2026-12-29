# 83_local_chemistry/section_83b_reexpress_change.R
# Do central and surrounding changes depend on the measurement scale?
# Unit: an adult pool contrast in one matched arm and one band.
# Inputs: 81d band percentages, 82d and e weights. No 83a matches required.
# Outputs: 83_local_chemistry/tables/{logit.rds,odds.tsv}
# Working directory: research/R
# Rscript 83_local_chemistry/section_83b_reexpress_change.R

suppressPackageStartupMessages({
  library(Matrix)
  library(dplyr)
})
source("83_local_chemistry/local_effects.R")
dir.create(chemistry_tables,recursive=TRUE,showWarnings=FALSE)
panel <- read_panel_map()
weights <- single_pair_design()
blocks <- block_weights(weights,panel)
print(head(blocks$keys))
print(head(blocks$denominator[,1:4]))

# 1. Fractions near 0 and 100 have little room to change in one
# direction. Compare percentage points and log2 odds without offsets
# on these strictly interior group averages.
core <- odds_by_assignment(blocks,panel_dna("core"),"core")
print(head(select(core,all_of(allocation_keys),ctrl,mut,T,lo0)))

# 2. The full effect is the average log odds difference across
# allocated pairs, keeping the same log transformation in each omission.
other <- lapply(c("mid","outer"),function(k) odds_by_assignment(blocks,panel_dna(k),k))
all <- bind_rows(core,bind_rows(other))
report <- band_contrasts_table(all,"zone")
print(report %>% filter(mask=="main",contrast %in% c("A_vs_neither","U_vs_neither","both_vs_A","both_vs_U")) %>%
         select(contrast,zone,T,lo_change,lo_lower,lo_upper))
saveRDS(all,file.path(chemistry_tables,"logit.rds"))
write_precise(report,file.path(chemistry_tables,"odds.tsv"))
cat(nrow(report),"odds and percentage-point summaries in",chemistry_tables,"\n")
