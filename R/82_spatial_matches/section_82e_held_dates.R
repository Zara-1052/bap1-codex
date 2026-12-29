# 82_spatial_matches/section_82e_held_dates.R
# Do the selected marks still change on dates excluded from selection and calibration?
# Unit: one group in one fitted model and its held date.
# Inputs: 82d group diagnostics, balance terms and 81d original weights.
# Outputs: 82_spatial_matches/tables/{held_summary.tsv,diagnostics.tsv.gz,
# balance_terms.tsv.gz,earlier_weights.rds}
# Working directory: research/R
# Rscript 82_spatial_matches/section_82e_held_dates.R

suppressPackageStartupMessages(library(dplyr))
source("82_spatial_matches/matched_weights.R")
folder <- Sys.getenv("BAP1_MATCH_INPUT",match_fits)
checks <- balance_results("checks",folder=folder)
terms <- balance_results("terms",folder=folder)
stopifnot(!anyDuplicated(checks[allocation_keys]),
          !anyDuplicated(terms[c(model_keys,"rot","fold","term")]))

# 1. Compare the number of selected peaks with effective counts.
# D is a mutant-control log2 difference. C is the log2 control level.
# Neither column below is from the date used for calibration.
held <- unlist(lapply(c("full","core","mid","outer"),function(band)
          paste0(band,c("_ub_D","_ub_C","_ac_D","_ac_C"))))
fields <- c("n","ess","peak_weight","max_mismatch",held)
summary <- checks %>% group_by(across(all_of(c(model_keys,"group")))) %>%
    summarise(across(all_of(fields),mean),.groups="drop")
print(summary %>% filter(mask=="main",spec=="group",model=="control") %>%
    select(group,n,ess,peak_weight,max_mismatch,full_ub_D,full_ac_D))
print(terms %>% filter(mask=="main",model=="control") %>% arrange(desc(max_gap)) %>% head())

# 2. Other matched comparisons predate the three-way split.
# Their eight assignments index an early half and a sex-specific
# adult half. Preserve both labels for choosing the outcome pools.
earlier <- earlier_design()
print(head(earlier))
print(earlier %>% group_by(spec,group) %>%
  summarise(assignments=n_distinct(rot,fold),rows=n(),nonzero=sum(w>0),.groups="drop"))
write_precise(summary,file.path(match_tables,"held_summary.tsv"))
write_precise(checks,file.path(match_tables,"diagnostics.tsv.gz"))
write_precise(terms,file.path(match_tables,"balance_terms.tsv.gz"))
saveRDS(earlier,file.path(match_tables,"earlier_weights.rds"))
cat(nrow(checks),"group checks and",nrow(terms),"term checks in",match_tables,"\n")
