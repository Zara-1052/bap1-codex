# 65_methylation_context/historical/section_65m06h_design_errors.R
# Historical v8 and v8b. Why were there no island or TSS edgeR calls?
# Unit    One unique autosomal coordinate in the original verification.
# Inputs  65m04 total reads and 65m06 matching model with success intercept.
# Outputs 65_methylation_context/historical/island_{all,filtered}.rds and island_design*.tsv.
# From research/R in mariner_env run   Rscript 65_methylation_context/historical/section_65m06h_design_errors.R

suppressPackageStartupMessages(library(dplyr))
source("65_methylation_context/island_models.R")
dir.create(historical,showWarnings=FALSE,recursive=TRUE)
meta <- read_meta() %>% arrange(release_order)
d <- readRDS(file.path(tables,"islands_tss_total.rds"))
repaired <- readRDS(file.path(tables,"island_models_total.rds"))

# 1. A pool intercept multiplies both outcomes. Without a column for
# success itself, the eight logits must average zero, even for nearly
# unmethylated regions. Display the missing column side by side.
terms <- pool_contrasts(meta)
wrong <- success_design(terms,FALSE)
fixed <- success_design(terms,TRUE)
print(wrong)
print(fixed)
stopifnot(all(wrong==fixed[,colnames(fixed)!="Me"]))

# 2. The first fit includes constant rows. Filtering and robust edgeR
# in the next attempt improve moderation but retain the omitted column.
all_rows <- island_models(d,meta,filter=FALSE,intercept=FALSE)
filtered <- island_models(d,meta,filter=TRUE,intercept=FALSE)
saveRDS(all_rows,file.path(historical,"island_all.rds"))
saveRDS(filtered,file.path(historical,"island_filtered.rds"))
summary <- bind_rows(v8=all_rows$genotype,v8b=filtered$genotype,v8e=repaired$genotype,.id="version")
print(summary)
write_precise(summary,file.path(historical,"island_designs.tsv"))
sex <- bind_rows(v8=all_rows$sex,v8b=filtered$sex,v8e=repaired$sex,.id="version")
write_precise(sex,file.path(historical,"island_design_sex.tsv"))

# 3. Hold the original num_total denominator fixed in both changes.
# The separate 65m06 comparison then changes just the depth definition.
impact <- bind_rows(filter_and_robust=compare_island_calls(all_rows$tests,filtered$tests),
                    add_success=compare_island_calls(filtered$tests,repaired$tests),.id="step") %>%
  group_by(step,context,mark,test) %>% summarise(added=sum(added),lost=sum(lost),
    max_q_change=max(abs(old_q-new_q)),.groups="drop")
print(impact)
write_precise(impact,file.path(historical,"island_design_impact.tsv"))
cat("Saved both historical fits and their measured consequences in",historical,"\n")
