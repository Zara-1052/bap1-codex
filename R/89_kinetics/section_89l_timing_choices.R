# 89_kinetics/section_89l_timing_choices.R
# Which statements about timing survive a change of prediction task?
# Unit is an age group with a stated rule for using adult mutant information.
# Inputs are 89f model estimates, 89h predictions and 89j illustrative rates.
# Outputs in 89_kinetics/tables are reported_groups.tsv, timing_choices.tsv
# and measurement_limits.tsv.
# Working directory is research/R
# Rscript 89_kinetics/section_89l_timing_choices.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
tables <- "89_kinetics/tables"
models <- data.table::fread(file.path(tables,"comparison.tsv.gz"),data.table=FALSE)
held <- read.delim(file.path(tables,"heldout.tsv"))
exact <- read.delim(file.path(tables,"exact_example.tsv"))
reported <- data.frame(direction=c("loss","loss","loss","gain","gain"),
                       selection=c("at_least_20","ac_down","ac_up","at_least_20","k4_and_ring"))

# 1. Each model in this table learns a time fraction on other chromosomes
# and the opposite sex in the same direction. The matched rows for H and
# the typed sum T must contain the same number of complete assignments.
self <- held %>% filter(direction==trained)
H <- self %>% filter(metric=="h") %>%
  select(direction,selection,complete,H_adult=observed,H_linear=linear,H_steps=predicted,
         H_error=error,H_min=err_min,H_max=err_max)
T_values <- self %>% filter(metric=="t") %>%
  select(direction,selection,complete,T_adult=observed,T_steps=predicted,T_error=error)
comparison <- reported %>%
  left_join(H,by=c("direction","selection"),relationship="one-to-one") %>%
  left_join(T_values,by=c("direction","selection","complete"),relationship="one-to-one")
if (anyNA(comparison)) {
  print(comparison[!complete.cases(comparison), ])
  stop("A requested group lacks complete paired summaries")
}
print(comparison %>% select(direction,selection,H_adult,H_linear,H_steps,T_adult,T_steps))
write_precise(comparison,file.path(tables,"reported_groups.tsv"))

# 2. Compare held-out predictions with fits that use the mutant adult
# total, then with a solution that also uses its H amount. The last one
# can match by design. The first remains sensitive to the local signals.
fixed <- models %>% filter(version=="raw",selection=="at_least_20") %>%
  select(direction,conditioned_time=progress,conditioned_H=h_pred,
         conditioned_linear=h_linear,conditioned_error=h_error)
free <- exact %>% transmute(direction,selected_rate,exact_time=t_min,exact_H=h_min)
timing <- comparison %>% filter(selection=="at_least_20") %>%
  left_join(fixed,by="direction",relationship="one-to-one") %>%
  left_join(free,by="direction",relationship="one-to-one")
print(timing %>% select(direction,H_adult,H_steps,conditioned_H,exact_H,conditioned_time,exact_time))
write_precise(timing,file.path(tables,"timing_choices.tsv"))
cat("Applying the loss progression to gaining windows, observed minus predicted T in points\n")
print(held %>% filter(direction=="gain",trained=="loss",selection=="at_least_20",metric=="t") %>%
       select(complete,observed,predicted,error,err_min,err_max))

# 3. Compare residuals in the same set of windows, varying only the
# treatment of unknown calls or of H missed in assay controls.
loss <- models %>% filter(direction=="loss",selection=="at_least_20")
estimates <- loss %>%
  transmute(version,h_error,change_from_typed=h_error-h_error[version=="raw"],
    type=case_when(version=="raw" ~ "typed",
                   startsWith(version,"all_unknown") ~ "unknown allocation",TRUE ~ "assay transfer"))
limits <- estimates %>% group_by(type) %>%
  summarise(low=min(h_error),high=max(h_error),max_abs_change=max(abs(change_from_typed)),.groups="drop")
print(limits)
write_precise(limits,file.path(tables,"measurement_limits.tsv"))
cat("Saved prediction tasks and error limits in",tables,"\n")
