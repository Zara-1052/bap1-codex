# 68_amount/section_68nm07_preference_sensitivity.R
# Which estimated directions survive an alternative choice of CpGs or score?
# Unit: each named level or slope, with a separate observation count range across screens.
# Inputs: 68ns02 coverage, 68nm05 estimates and 68nm06 common-unit contrasts.
# Outputs: tables/{eligibility,levels,key_slopes,replicates,preference_comparison}.tsv and sensitivities.tsv.gz.
# Working directory: research/R
# Rscript 68_amount/section_68nm07_preference_sensitivity.R

suppressPackageStartupMessages(library(dplyr))
source("68_amount/analysis_sets.R")
read_result <- function(file) data.table::fread(file.path(amount_tables,file),data.table=FALSE)
core <- read_result("core_slopes.tsv.gz")
contrasts <- read_result("core_differences.tsv.gz")
scales <- read_result("scale_contrasts.tsv.gz")
coverage <- read.delim(file.path(nano_site_tables,"coverage.tsv"))
ages <- c("stable","gain","loss")
display <- c("T","M","H","amount","composition","share_weighted","failed","valid")
columns <- c("value","lo","hi","split_lo","split_hi")

# 1. Count the percentage of all eligible original windows and CpGs
# retained for each fit. The percentages vary with the screen, so
# compute each denominator before taking extrema.
eligibility <- coverage %>% filter(group %in% main_groups) %>%
  mutate(tile_pct=100*tiles2/base_tiles,dyad_pct=100*dyads2/base_dyads) %>%
  group_by(group,stage) %>%
  summarise(across(c(base_tiles,base_dyads,tiles2,dyads2,tile_pct,dyad_pct),
            list(min=min,max=max)),.groups="drop")
print(filter(eligibility,stage=="primary"))
write_precise(eligibility,file.path(amount_tables,"eligibility.tsv"))

# 2. Keep the background level separate from the association per
# preference unit. The two mice are combined only after fitting.
primary <- core %>% filter(version=="primary",group %in% main_groups)
levels <- primary %>% filter(kind=="dyad",model=="level")
key <- primary %>% filter(sample=="mice",model=="common",group %in% ages,
                          predictor %in% c("TM","A"),outcome %in% display)
write_precise(levels,file.path(amount_tables,"levels.tsv"))
write_precise(key,file.path(amount_tables,"key_slopes.tsv"))
print(key %>% filter(group=="loss",predictor=="TM",outcome %in% c("T","H","amount","composition","share_weighted")) %>%
             select(kind,outcome,value,lo,hi))
print(levels %>% filter(sample %in% c("mice","P12_control","adult_control","adult_mutant",
              "adult_mutant_minus_adult_control"),outcome %in% c("T","M","H","share_weighted")) %>%
             select(group,sample,outcome,value))
for (x in list(primary,contrasts)) {
  print(x %>% filter(version=="primary",sample=="mice",model %in% c("common","marginal"),
           predictor %in% c("A","TM"),outcome %in% c("H","T","share_weighted")) %>%
           select(kind,group,predictor,model,outcome,value))
}
print(filter(scales,sample=="mice",version=="primary",model=="common",
             group %in% c("gain","loss"),outcome %in% c("H","T")))

# 3. Distinguish agreement between technical runs from agreement
# between independent mice. Lab controls have no separate strand rate.
replicates <- primary %>% filter(group!="all",model=="common",predictor %in% c("A","TM"),
  sample %in% c(mouse_ids,tech_ids,"mice","adult_control"),outcome %in% display) %>%
  select(kind,group,sample,predictor,outcome,all_of(columns))
write_precise(replicates,file.path(amount_tables,"replicates.tsv"))
comparison <- primary %>% filter(sample=="mice",group %in% ages,
   outcome %in% c("H","T","share_weighted"),predictor %in% c("TM","TH","both_TET","E1","E2","A","B","D1")) %>%
   select(kind,group,model,predictor,outcome,all_of(columns))
write_precise(comparison,file.path(amount_tables,"preference_comparison.tsv"))

# 4. Keep all variants, including the sparse palindromic controls.
# A blank combination means no estimate was produced under that rule.
variants <- list(core,read_result("support_slopes.tsv.gz"),read_result("specificity_slopes.tsv.gz"))
sensitivities <- bind_rows(variants) %>% filter(sample=="mice",model=="common",
    predictor %in% c("A","TM"),group %in% key_groups,outcome %in% c(setdiff(display,"M"),"share"))
stopifnot(!anyDuplicated(sensitivities[c("kind","group","predictor","version","outcome")]))
print(sensitivities %>% filter(group=="loss",predictor=="TM",outcome %in% c("H","share_weighted")) %>%
          select(kind,version,outcome,value,lo,hi,dyads_min,dyads_max))
write_precise(sensitivities,file.path(amount_tables,"sensitivities.tsv.gz"))
cat("Saved",nrow(sensitivities),"sensitivity estimates in",amount_tables,"\n")
