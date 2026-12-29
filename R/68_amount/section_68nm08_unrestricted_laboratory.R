# 68_amount/section_68nm08_unrestricted_laboratory.R
# Does fitting only the lab pools recover their original within-window effects?
# Unit: one matched group, model, term, cohort and measured outcome.
# Inputs: 68nm05 unrestricted lab estimates and 53j independent per-pool fits.
# Outputs: tables/lab_alignment.tsv.gz, reference_check.tsv and lab_unpaired.tsv.gz.
# Working directory: research/R
# Rscript 68_amount/section_68nm08_unrestricted_laboratory.R

suppressPackageStartupMessages(library(dplyr))
source("68_amount/analysis_sets.R")
read_values <- function(file) data.table::fread(file,data.table=FALSE,na.strings="NA")
earlier <- read_values("53_sequence/tables/lab_effects.tsv.gz")
rerun <- read_values(file.path(amount_tables,"laboratory_slopes.tsv.gz"))
fields <- c("value","lo","hi","tiles_min","tiles_max","dyads_min","dyads_max")
keys <- c("effect","outcome","feature","group","model")

# 1. Chapter 53 estimates each pool's slope before averaging pools.
# Here we average the same held-out pool rates before fitting the model.
# Equal weights and the same predictors should give the same coefficients.
parent <- earlier %>% filter(version=="primary",source=="lab") %>%
    select(all_of(c(keys,fields)))
local <- rerun %>% filter(version=="lab_full",sample %in% lab_ids,
    outcome %in% c("T","H","M","untyped","valid"),
    model %in% c("level","marginal","common","joint","formation","titration")) %>%
    mutate(effect=c("P12_ctrl","P12_mut","adult_ctrl","adult_mut")[match(sample,lab_ids)],
           feature=predictor,outcome=recode(outcome,T="total",valid="depth")) %>%
    select(all_of(c(keys,fields)))
unpaired <- anti_join(local,parent,by=keys)
outside <- anti_join(parent,local,by=keys)
print(head(unpaired))
cat(nrow(outside),"chapter 53 rows outside this assay comparison\n")
write_precise(outside,file.path(amount_tables,"lab_unpaired.tsv.gz"))
stopifnot(!nrow(unpaired))
comparison <- left_join(local,parent,by=keys,relationship="one-to-one",suffix=c("_here","_parent"))

# 2. Keep the two unrounded estimates and the effect of reporting
# precision separate. The original cross-study table compared decimal
# exports. Recreate that stage without rounding the input to a model.
comparison$absolute_gap <- abs(comparison$value_here-comparison$value_parent)
comparison$displayed_gap <- abs(as.numeric(sprintf("%.10g",comparison$value_here))-
                                      as.numeric(sprintf("%.11g",comparison$value_parent)))
summary <- comparison %>% group_by(group,outcome) %>%
            summarise(size=n(),max=max(displayed_gap),.groups="drop")
print(comparison[which.max(comparison$absolute_gap),])
write_precise(comparison,file.path(amount_tables,"lab_alignment.tsv.gz"))
write_precise(summary,file.path(amount_tables,"reference_check.tsv"))
cat("Saved",nrow(comparison),"one-to-one model comparisons in",amount_tables,"\n")
