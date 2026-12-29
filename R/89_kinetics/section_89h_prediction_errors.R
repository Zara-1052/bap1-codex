# 89_kinetics/section_89h_prediction_errors.R
# Which acetylation subsets disagree with a common progression fraction?
# Unit is one sex and discovery assignment with all five chromosome sets.
# Inputs are 89g predictions and eligibility failures.
# Outputs in 89_kinetics/tables are heldout.tsv, prediction_support.tsv
# and assignment_errors.tsv.gz.
# Working directory is research/R
# Rscript 89_kinetics/section_89h_prediction_errors.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
tables <- "89_kinetics/tables"
predicted <- data.table::fread(file.path(tables,"heldout_predictions.tsv.gz"),data.table=FALSE)
skips <- read.delim(file.path(tables,"ineligible.tsv"))
fields <- c("observed","stage","linear","wt_change","predicted","error","linear_error")
strata <- c("direction","selection","trained","metric")

# 1. Exclude the full assignment if even one chromosome set cannot be
# scored. Retain the failed target and its four neighbors for inspection.
all_targets <- bind_rows(
  predicted %>% distinct(early,late,test,fold,direction,selection,n) %>% mutate(reason="scored"),
  skips)
support <- all_targets %>% group_by(direction,selection,early,late,test) %>%
  summarise(sets=n_distinct(fold),scored=sum(reason=="scored"),
            windows=sum(n),usable_windows=sum(n[reason=="scored"]),.groups="drop") %>%
  mutate(complete=scored==5)
stopifnot(all(support$sets==5))
print(filter(support,!complete) %>% count(direction,selection,scored))
write_precise(support,file.path(tables,"prediction_support.tsv"))

# 2. In a single sex and assignment, weight each held-out set by its
# window count. Absolute error is averaged after taking the absolute value
# of each set's mean error. It is not a CpG prediction error.
values <- predicted %>%
  tidyr::pivot_longer(matches("^[thm]_"),names_to=c("metric",".value"),
                      names_pattern="^([thm])_(.*)$")
show <- values %>%
  filter(direction=="loss",trained=="loss",selection=="ac_down",metric=="h",
         early==1,late==1,test=="F") %>%
  select(fold,n,observed,predicted,error,linear,linear_error)
print(show)
cat("One assignment, observed minus predicted 5hmCG in points\n")
print(with(show,weighted.mean(error,n)))
by_assignment <- values %>%
  group_by(across(all_of(c(strata,"early","late","test")))) %>%
  filter(n_distinct(fold)==5) %>%
  summarise(error_mae=weighted.mean(abs(error),n),
            linear_error_mae=weighted.mean(abs(linear_error),n),
            across(all_of(fields), ~weighted.mean(.x,n)),
            windows=sum(n),.groups="drop")
write_precise(by_assignment,file.path(tables,"assignment_errors.tsv.gz"))

# 3. Each complete assignment and sex has equal weight. The observed
# error range shows sensitivity to pool choice. It cannot estimate
# uncertainty across independent cohorts because the mice are reused.
summary <- by_assignment %>% group_by(across(all_of(strata))) %>%
  summarise(complete=n(),err_min=min(error),err_max=max(error),
            across(all_of(c(fields,"error_mae","linear_error_mae")),mean),.groups="drop")
stopifnot(all(filter(summary,selection=="at_least_20")$complete==8))
print(summary %>% filter(metric=="h",trained==direction,
                         selection %in% c("at_least_20","ac_up","ac_down","k4_and_ring")) %>%
        select(direction,selection,complete,observed,linear,predicted,error,err_min,err_max))
write_precise(summary,file.path(tables,"heldout.tsv"))
cat(nrow(summary),"summaries saved under",tables,"\n")
