# 65_methylation_context/section_65m06_classified_depth.R
# What happens to island and TSS calls when the denominator matches the stated method?
# Unit    A unique autosomal island or TSS, tested for 5mCG and 5hmCG.
# Inputs  65m04 raw-total and classified-depth counts, 65m01 library key.
# Outputs 65_methylation_context/tables/island_models_{total,classified}.rds,
#         island_{genotype,sex,changes,impact}.tsv and island_call_changes.tsv.gz.
# From research/R in mariner_env run   Rscript 65_methylation_context/section_65m06_classified_depth.R

suppressPackageStartupMessages(library(dplyr))
source("65_methylation_context/island_models.R")
meta <- read_meta() %>% arrange(release_order)
all_reads <- readRDS(file.path(tables,"islands_tss_total.rds"))
classified <- readRDS(file.path(tables,"islands_tss_classified.rds"))

# 1. The released v5 verification used num_total. The auditor used
# modified plus unmodified. See both the selected CpGs and the changed
# denominator for a single island before comparing the fitted models.
i <- which(all_reads$tested & all_reads$pass_cpg!=classified$pass_cpg)[1]
print(all_reads[i,c("chrom","start","end","pass_cpg","bed_num_contexts")])
print(data.frame(pool=meta$sample_id,
                 total=as.vector(tabix_matrix(all_reads[i,],"tot")),
                 classified=as.vector(tabix_matrix(classified[i,],"tot"))))
print(success_design(pool_contrasts(meta)))

# 2. Both fits contain the success intercept and keep constant
# features in the BH denominator. Only the definition of depth varies.
initial <- island_models(all_reads,meta)
corrected <- island_models(classified,meta)
saveRDS(initial,file.path(tables,"island_models_total.rds"))
saveRDS(corrected,file.path(tables,"island_models_classified.rds"))
genotype <- bind_rows(total=initial$genotype,classified=corrected$genotype,.id="depth")
sex <- bind_rows(total=initial$sex,classified=corrected$sex,.id="depth")
print(genotype)
write_precise(genotype,file.path(tables,"island_genotype.tsv"))
write_precise(sex,file.path(tables,"island_sex.tsv"))

# 3. Changes in totals alone can conceal a swap between two calls.
# Match each modification on chromosome and both BED boundaries.
change <- compare_island_calls(initial$tests,corrected$tests)
impact <- change %>% group_by(context,mark,test) %>%
  summarise(before=sum(old_q<.05),after=sum(new_q<.05),added=sum(added),lost=sum(lost),
            max_q_change=max(abs(old_q-new_q)),.groups="drop")
print(impact)
write_precise(change,file.path(tables,"island_call_changes.tsv.gz"))
write_precise(impact,file.path(tables,"island_impact.tsv"))
sex_impact <- initial$sex %>% inner_join(corrected$sex,by=c("context","mark","pseudo"),
                                        relationship="one-to-one",suffix=c("_before","_after"))
write_precise(sex_impact,file.path(tables,"island_changes.tsv"))
cat("Saved exact comparisons of the two depth definitions in",tables,"\n")
