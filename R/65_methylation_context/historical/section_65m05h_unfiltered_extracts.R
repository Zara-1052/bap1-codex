# 65_methylation_context/historical/section_65m05h_unfiltered_extracts.R
# Historical v4. How did constant response rows change variance moderation?
# Unit    A unique tested coordinate with its eight laboratory fractions.
# Inputs  65m05 extract_inputs.rds, extract_tests.tsv.gz and extract_genotype.tsv.
# Outputs 65_methylation_context/historical/unfiltered_extract*.tsv and fits.rds.
# From research/R in mariner_env run   Rscript 65_methylation_context/historical/section_65m05h_unfiltered_extracts.R

suppressPackageStartupMessages(library(dplyr))
source("65_methylation_context/extract_models.R")
dir.create(historical,recursive=TRUE,showWarnings=FALSE)
inputs <- readRDS(file.path(tables,"extract_inputs.rds"))
revised <- read.delim(file.path(tables,"extract_tests.tsv.gz"))
calls <- read.delim(file.path(tables,"extract_genotype.tsv"))

# 1. The first fit included all-constant rows. Reproduce the warnings
# and inspect the number of zero variances before counting discoveries.
print(table(variable=apply(inputs$cgi_mc$y,1,var)>1e-12))
original <- extract_review(inputs,screen="all")
saveRDS(original$fits,file.path(historical,"unfiltered_extract_fits.rds"))
write_precise(original$genotype,file.path(historical,"unfiltered_extract_genotype.tsv"))
write_precise(original$sex,file.path(historical,"unfiltered_extract_sex.tsv"))

# 2. Track which calls changed after excluding constants from the fit
# while retaining them in the family. The earlier and revised choices
# use the same measured intervals and the same pool order.
differences <- original$rows %>% select(context,mark,row,old_q=q) %>%
  inner_join(revised %>% select(context,mark,row,new_q=q),
             by=c("context","mark","row"),relationship="one-to-one") %>%
  group_by(context,mark) %>% summarise(added=sum(old_q>=.05 & new_q<.05),
    lost=sum(old_q<.05 & new_q>=.05),.groups="drop")
impact <- original$genotype %>% select(context,mark,before=G_calls) %>%
  inner_join(calls %>% select(context,mark,after=G_calls),by=c("context","mark")) %>%
  inner_join(differences,by=c("context","mark"))
stopifnot(all(impact$after-impact$before==impact$added-impact$lost))
print(impact)
write_precise(impact,file.path(historical,"unfiltered_extract_impact.tsv"))
cat("Saved the historical variance comparison in",historical,"\n")
