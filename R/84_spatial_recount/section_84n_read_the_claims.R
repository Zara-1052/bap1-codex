# 84_spatial_recount/section_84n_read_the_claims.R
# How much of the separation in total modified CG is 5mCG?
# Which version of the CAC contrast changes sign?
# Unit: an adult effect in percentage points for a specified band and group.
# Inputs: 84b DNA changes, 84h refit differences.
# Outputs: 84_spatial_recount/tables/{core_chemistry,CAC_scales}.tsv
# Working directory: research/R
# Rscript 84_spatial_recount/section_84n_read_the_claims.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
here <- "84_spatial_recount/tables"
recount <- read.delim(file.path(here,"recount.tsv"))
changes <- read.delim(file.path(here,"refit_differences.tsv"))

# 1. Compare each chemical component on its native scale. T includes
# untyped modified bases. The share uses only H and M. An H decline
# can therefore coexist with a share increase.
center <- recount %>% filter(design=="raw_U",zone=="core",startsWith(outcome,"adult_"))
amount <- center %>% select(comparison,outcome,effect) %>%
  tidyr::pivot_wider(names_from=outcome,values_from=effect,names_prefix="change_") %>%
  mutate(change_untyped=change_adult_T-change_adult_M-change_adult_H)
print(amount)
print(filter(center,outcome=="adult_share") %>% select(comparison,effect,genome_lo,genome_hi))
write_precise(amount,file.path(here,"core_chemistry.tsv"))

# 2. The order A minus U for CAC at 1–2 kb can reverse when we
# switch to rank selection. Distinguish a fixed-depth ranking from
# one with the plotted multipliers. Never round the log output twice.
scales <- changes %>% filter(contrast=="A_vs_U") %>%
  transmute(variant,mid_CAC,log_display=sprintf("%+.3f",mid_CAC),
            from_log=sprintf("%+.2f",as.numeric(log_display)),direct=sprintf("%+.2f",mid_CAC))
print(scales)
write_precise(scales,file.path(here,"CAC_scales.tsv"))
cat("Saved the chemical accounting and CAC scale comparison in",here,"\n")
