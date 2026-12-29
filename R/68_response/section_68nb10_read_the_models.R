# 68_response/section_68nb10_read_the_models.R
# How much information about the Bap1 response does a strand measurement add?
# Unit: a coefficient, an individual pool comparison or an increment in predictive performance.
# Inputs: 68nb05–09 estimates, independent checks, residual correlations and pair comparisons.
# Outputs: tables/response_key.tsv, response_adult_pools.tsv, predictive_value.tsv, direct_response.tsv and model panels.
# Working directory: research/R
# Rscript 68_response/section_68nb10_read_the_models.R

suppressPackageStartupMessages(library(dplyr))
source("68_response/response_models.R")
effects <- read_response("phenotype_effects.tsv.gz")
individual <- read_response("phenotype_individual.tsv.gz")
predictions <- read_response("phenotype_predict.tsv.gz")
extended <- read_response("additional_predict.tsv.gz")
reliability <- read_response("phenotype_reliability.tsv.gz")
direct <- read_response("response_pairs.tsv.gz")
numbers <- c("value","lo","hi","split_lo","split_hi")
focus <- c("total_adult","total_normal","total_interaction","total_P12","H_adult","M_adult")

# 1. Keep the screens and both animal measurements visible. Compare
# the ordered baselines before checking the four independent adult
# laboratory contrasts (sex and batch).
main <- effects %>% filter(version=="primary",sample=="mean")
key <- main %>% filter(outcome %in% focus,model %in% c("quality","screen","sequence","none")) %>%
   select(group,variable,outcome,model,all_of(numbers))
pools <- individual %>% filter(model=="quality",version=="primary",outcome=="total_adult") %>%
   group_by(group,variable,sex,adult_held) %>% summarise(value=mean(value),.groups="drop")
average <- pools %>% group_by(group,variable) %>% summarise(estimate=mean(value),.groups="drop") %>%
  inner_join(filter(key,model=="quality",outcome=="total_adult"),by=c("group","variable"),relationship="one-to-one")
stopifnot(nrow(average)==16L,max(abs(average$estimate-average$value))<1e-8)
print(filter(pools,group=="gain_both"))
write_precise(key,file.path(response_tables,"response_key.tsv"))
write_precise(pools,file.path(response_tables,"response_adult_pools.tsv"))

# 2. Compare the unshifted and shifted scores and the independent
# animals before averaging. A high residual correlation may reflect
# shared chemical measurement as well as a reproducible pattern.
by_model <- main %>% filter(outcome %in% c("total_normal","total_adult","total_interaction")) %>%
    select(group,variable,outcome,model,value) %>% tidyr::pivot_wider(names_from=model,values_from=value)
by_sample <- effects %>% filter(version=="primary",model=="quality",outcome=="total_adult")
quality <- by_sample %>% select(group,variable,sample,value) %>%
    tidyr::pivot_wider(names_from=sample,values_from=value)
shift <- by_sample %>% filter(sample %in% c("mean","shift")) %>%
   select(group,variable,value,lo,hi,split_min,split_max)
by_mouse <- reliability %>% filter(version=="primary") %>% select(group,variable,model,value) %>%
   tidyr::pivot_wider(names_from=model,values_from=value)
performance <- predictions %>% filter(version=="primary",outcome %in% c("total_adult","total_normal"),
       model %in% c("quality","screen")) %>% select(group,outcome,model_score,sample,model,value) %>%
   tidyr::pivot_wider(names_from=c(model_score,sample,model),values_from=value)
print(filter(quality,group=="gain_both"))
print(by_mouse)
for (name in c("by_model","quality","shift","by_mouse","performance")) {
  write_precise(get(name),file.path(response_tables,paste0("inspection_",name,".tsv")))
}

# 3. Estimate the additional predictive value only after fitting
# each baseline. These are percentage points of explained variation,
# not percentage points of modified DNA.
cross <- predictions %>% filter(version=="primary",sample=="mean")
extra <- extended %>% filter(model!="replicate")
scores <- bind_rows(cross,extra) %>% filter(outcome=="total_adult",model_score=="increment") %>%
     select(group,model,all_of(numbers))
paired <- direct %>% filter(sample=="mice",unit=="difference",
        metric %in% c("adult","orient_fail","ont_T","ctrl_adult")) %>%
     select(group,spec,metric,all_of(numbers))
print(filter(scores,group %in% c("gain_both","loss_ac_loss")))
print(filter(paired,group=="gain_both"))
write_precise(scores,file.path(response_tables,"predictive_value.tsv"))
write_precise(paired,file.path(response_tables,"direct_response.tsv"))
cat("Saved adult effects, negative controls, residual agreement and prediction panels in",response_tables,"\n")
