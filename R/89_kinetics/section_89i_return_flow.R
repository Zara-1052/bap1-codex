# 89_kinetics/section_89i_return_flow.R
# How much does the predicted 5hmCG level depend on an unobserved return flow?
# Unit is one window group, direction and assumed rate over the age interval.
# Inputs are the typed endpoint means from 89b.
# Outputs in 89_kinetics/tables are return_flow, return_fits and return_grid TSVs.
# Working directory is research/R
# Rscript 89_kinetics/section_89i_return_flow.R

suppressPackageStartupMessages(library(dplyr))
source("89_kinetics/return_flow.R")
source("shared/precision.R")
tables <- "89_kinetics/tables"
endpoints <- read.delim(file.path(tables,"endpoints.tsv"))
speeds <- c(0,.025,.05,.1,.25,.5,1,2,4)
panels <- c("at_least_20","ac_down","ac_up","k4_and_ring")
observed <- endpoints %>%
  filter(direction %in% c("gain","loss"),selection %in% panels) %>%
  transmute(direction,selection,stage,M=mc,H=hmc,U=100-M-H)

# 1. Release the absorbing-state assumption. During net loss, U can
# re-enter M. During net gain, H can return to U. For each chosen value
# estimate the other two rates using only control M and H endpoints.
example <- filter(observed,direction=="loss",selection=="at_least_20")
x <- endpoint_matrix(example)
one <- match_return(x,"loss",.1)
print(one$g)
print(one$solutions)
print(one$result)
print(head(filter(one$grid,abs(gap_U)<.25)))

# 2. Use the mutant typed total to stop the trajectory. When this total
# cannot be reached before t=1, record the failed prediction and keep the
# full trajectory for inspection. Compare H only at crossings.
scenarios <- tidyr::expand_grid(direction=c("gain","loss"),selection=panels,unmeasured=speeds)
answers <- list()
for(i in seq_len(nrow(scenarios))) {
  scenario <- scenarios[i, ]
  chosen <- filter(observed,direction==scenario$direction,selection==scenario$selection)
  x <- endpoint_matrix(chosen)
  fit <- match_return(x,scenario$direction,scenario$unmeasured)
  answers[[i]] <- list(summary=bind_cols(scenario,fit$result),
                       attempts=bind_cols(scenario,fit$solutions),
                       grid=if (!is.null(fit$grid)) bind_cols(scenario,fit$grid))
  if(i %% length(speeds)==0) cat(i,scenario$direction,scenario$selection,"\n")
}
results <- bind_rows(lapply(answers,"[[","summary"))
starts <- bind_rows(lapply(answers,"[[","attempts"))
grid <- bind_rows(lapply(answers,"[[","grid"))
print(count(results,direction,selection,status))
print(results %>% filter(direction=="loss",selection=="at_least_20") %>%
        select(unmeasured,a,b,roots,t_min,h_obs,h_min,h_miss_low))
write_precise(results,file.path(tables,"return_flow.tsv"))
write_precise(starts,file.path(tables,"return_fits.tsv"))
write_precise(grid,file.path(tables,"return_grid.tsv.gz"))
cat(nrow(results),"return-flow scenarios saved under",tables,"\n")
