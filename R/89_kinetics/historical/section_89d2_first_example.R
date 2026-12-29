# 89_kinetics/historical/section_89d2_first_example.R
# Which windows motivated the transient-intermediate counterexample?
# Unit is the normal-loss average before requiring a clear 4 kb neighborhood.
# Inputs from 45d are the primary shortfall table and from 45c trajectory_splits.
# Outputs are 89_kinetics/historical/initial_{data,example}.tsv.
# Working directory is research/R
# Rscript 89_kinetics/historical/section_89d2_first_example.R

suppressPackageStartupMessages(library(dplyr))
source("89_kinetics/two_steps.R")
source("shared/precision.R")
folder <- "89_kinetics/historical"
ages <- "45_acquisition/tables"
shortfall <- read.delim(file.path(ages,"shortfall.tsv"))
splits <- data.table::fread(file.path(ages,"trajectory_splits.tsv.gz"),data.table=FALSE)
stages <- c("P12_ctrl","P12_mut","adult_ctrl","adult_mut")

# 1. The proposal followed inspection of the primary trajectories and
# the straight-line residual. Include five common CpGs per clean tile.
# The later requirement that the entire 4 kb neighborhood clear masks
# was absent from this first comparison.
first <- shortfall %>% filter(panel=="primary",unit=="tiles",group=="loss20")
n <- splits %>% filter(panel=="primary",unit=="tiles",group=="loss20")
print(n %>% select(early,late,tiles,dyads))
get_mark <- function(field) first$value[match(paste0(field,"_",stages),first$measure)]
earlier <- data.frame(stage=stages,M=get_mark("mc"),H=get_mark("hmc"),total=get_mark("total"))
earlier$T <- earlier$M+earlier$H
earlier$U <- 100-earlier$T
print(earlier)
write_precise(earlier,file.path(folder,"initial_data.tsv"))

# 2. Fit the two control values and find the stopping time by matching
# the mutant adult typed sum. This was a post hoc choice of pathway.
x <- endpoint_matrix(earlier)
model <- fit_steps(x["P12_ctrl", ],x["adult_ctrl", ],"loss")
progress <- time_for_total(model,x["P12_mut", ],earlier$T[4])
pred <- predict_steps(model,x["P12_mut", ],progress)[1, ]
result <- data.frame(n_min=min(n$tiles),n_max=max(n$tiles),first=model$first,second=model$second,
                     progress=progress,observed_H=earlier$H[4],predicted_H=pred[["H"]],
                     error_points=earlier$H[4]-pred[["H"]])
print(result)
write_precise(result,file.path(folder,"initial_example.tsv"))
cat("Saved the initial comparison under",folder,"\n")
