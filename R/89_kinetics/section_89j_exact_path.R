# 89_kinetics/section_89j_exact_path.R
# Can the third rate absorb the remaining disagreement in 5hmCG?
# Unit is the main developmental direction, averaged over the assignments.
# Inputs are 89b endpoint means and 89i scenarios that bracket zero error.
# Outputs in 89_kinetics/tables are exact_example.tsv and figure_paths.tsv.
# Working directory is research/R
# Rscript 89_kinetics/section_89j_exact_path.R

suppressPackageStartupMessages(library(dplyr))
source("89_kinetics/return_flow.R")
source("89_kinetics/compare_composition.R")
source("shared/precision.R")
tables <- "89_kinetics/tables"
endpoints <- read.delim(file.path(tables,"endpoints.tsv"))
scenarios <- read.delim(file.path(tables,"return_flow.tsv"))
brackets <- list(gain=c(.5,1),loss=c(.1,.25))
main <- filter(endpoints,selection=="at_least_20") %>%
  transmute(direction,stage,M=mc,H=hmc,U=100-M-H)

# 1. At fixed rates the adult mutant total sets the stopping time.
# Now use its H value as well to select an exact path. The four fitted
# quantities explain the four independent adult composition values by
# construction. This is a counterexample to uniqueness.
exact_path <- function(x,path) {
  prior <- filter(scenarios,direction==path,selection=="at_least_20",
                  unmeasured %in% brackets[[path]])
  print(prior[c("direction","unmeasured","h_obs","h_min","h_miss_low")])
  stopifnot(nrow(prior)==2,prod(prior$h_miss_low)<0)
  gap <- function(back) {
    result <- match_return(x,path,back)$result
    stopifnot(result$status=="fitted", result$roots==1)
    result$h_miss_low
  }
  rate <- uniroot(gap,brackets[[path]],tol=1e-12)$root
  chosen <- match_return(x,path,rate)
  result <- chosen$result
  stopifnot(abs(result$h_miss_low) < 1e-6)
  control <- integrate_states(chosen$g,x["P12_ctrl", ],1)
  mutant <- integrate_states(chosen$g,x["P12_mut", ],result$t_min)
  stopifnot(max(abs(control-x["adult_ctrl", ])) < 1e-6,
            max(abs(mutant-x["adult_mut", ])) < 1e-6)
  data.frame(direction=path,selected_rate=rate,result,
             mutant_error=max(abs(mutant-x["adult_mut", ])))
}
loss <- endpoint_matrix(filter(main,direction=="loss"))
gain <- endpoint_matrix(filter(main,direction=="gain"))
selected <- bind_rows(exact_path(gain,"gain"),exact_path(loss,"loss"))
print(select(selected,direction,formation,first_oxidation,further_oxidation,t_min,h_miss_low))
write_precise(selected,file.path(tables,"exact_example.tsv"))

# 2. Draw three paths from the same P12 mutant. For the first two the
# stopping total uses adult information. Only the cycle uses the adult
# H fraction as well. Each path ends at its own fraction of one interval.
start <- loss["P12_mut", ]
f <- compare_paths(loss,"loss")
f$path <- "loss"
example <- filter(selected,direction=="loss")
cycle <- generator("loss",example$a,example$b,example$selected_rate)
fraction <- seq(0,1,length.out=160)
normal_change <- loss["adult_ctrl", ]-loss["P12_ctrl", ]
linear <- sweep(outer(fraction*f$progress_linear,normal_change),2,start,"+")
two_steps <- predict_steps(f,start,fraction*f$progress)
three_steps <- t(vapply(fraction,function(t) advance(cycle,start,t*example$t_min),start))
curves <- function(values,path) {
  typed <- values[,"M"]+values[,"H"]
  stopifnot(all(diff(typed)<0),abs(tail(typed,1)-(100-loss["adult_mut","U"]))<1e-7)
  data.frame(path,fraction,total=typed,m=values[,"M"],h=values[,"H"])
}
paths <- bind_rows(curves(linear,"linear"),curves(two_steps,"two_steps"),curves(three_steps,"cycle"))
print(filter(paths,fraction %in% c(0,1)))
write_precise(paths,file.path(tables,"figure_paths.tsv"))
cat(nrow(paths),"points saved under",tables,"\n")
