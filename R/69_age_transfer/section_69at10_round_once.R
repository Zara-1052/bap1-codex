# 69_age_transfer/section_69at10_round_once.R
# How should five reported cells be displayed from the fitted estimates?
# Unit    A coefficient or confidence limit in the two primary granule reports.
# Inputs  69at09 full-precision estimates. No archived value enters the calculation.
# Outputs 69_age_transfer/tables/{rounded_estimates,component_rounding}.tsv.
# From research/R in mariner_env run   Rscript 69_age_transfer/section_69at10_round_once.R

source("shared/precision.R")
out <- "69_age_transfer/tables"
results <- read.delim(file.path(out,"reported_quantities.tsv"))

# 1. Select the five cells that need a last-place correction. Two are
# upper bounds in the prefix, then the complete gap lower bound, M gap
# upper bound and the H coefficient change. Round once for reporting.
prefix <- results$document=="prefix" & results$line==24 & results$item %in% c(7,15)
complete <- results$document=="complete" & ((results$line==22 & results$item==4) |
                                           (results$line==30 & results$item %in% c(6,14)))
corrected <- results[prefix | complete,]
stopifnot(nrow(corrected)==5L)
corrected$two_decimals <- sprintf("%.2f",corrected$value)

# 2. The original logs displayed some limits to three decimals.
# Rounding a displayed value a second time could change the last
# digit, depending on the tie rule. The writing process is unknown.
thousandths <- round(1000*corrected$value)
corrected$three_decimals <- sprintf("%.3f",corrected$value)
corrected$two_step_half_up <- sprintf("%.2f",floor((thousandths+5)/10)/100)
corrected$two_step_half_even <- sprintf("%.2f",round(thousandths/10)/100)
print(corrected)
write_precise(corrected,file.path(out,"rounded_estimates.tsv"))

# 3. Direct H, T less M and a subtraction of already displayed slopes.
# Equality holds before rounding. Retain the original fitted H estimate.
slope <- subset(results,document=="complete" & line==30 & item %in% 12:14)
stopifnot(identical(slope$metric,c("T_slope","M_slope","H_slope")))
t <- slope$value[1]
m <- slope$value[2]
h <- slope$value[3]
stopifnot(abs((t-m)-h)<1e-9)
components <- data.frame(quantity=c("direct H","unrounded T less M","displayed T less M"),
                        value=c(h,t-m,round(t,2)-round(m,2)))
components$display <- sprintf("%.2f",components$value)
print(components)
write_precise(components,file.path(out,"component_rounding.tsv"))
cat("Saved the corrected displays and the separate rounding examples in",out,"\n")
