# 69_age_transfer/section_69at08_oxidation_sensitivity.R
# What directional OxBS bias would erase the external or between-study excess?
# Unit    A change in strand slope, percentage points per single-orientation SD.
# Inputs  69at07 combined, one-call slope on common gain sites.
# Outputs 69_age_transfer/tables/oxidation_sensitivity.tsv.
# From research/R in mariner_env run   Rscript 69_age_transfer/section_69at08_oxidation_sensitivity.R

source("shared/precision.R")
out <- "69_age_transfer/tables"
data <- read.delim(file.path(out,"recount.tsv"))
main <- subset(data,selection=="combined" & minimum==1L & rule=="slope")
print(subset(main,effect %in% c("Laas_age","evoC_age","age_difference"),
             select=c(effect,field,estimate,lo,hi)))

# 1. Only the external OxBS coefficient is perturbed. A shift raises
# measured M and reduces measured H, so the bias in M minus H is twice
# the bias in the oxidized slope change. Keep the BS slope fixed.
thresholds <- function(estimates) {
  at <- function(effect,field) {
    selected <- estimates[main$effect==effect & main$field==field]
    stopifnot(length(selected)==1L)
    selected
  }
  m <- at("Laas_age","M")
  h <- at("Laas_age","H")
  t <- at("Laas_age","T")
  stopifnot(abs(m+h-t)<1e-9)
  question <- c("Laas_age","age_difference")
  delta <- c(at("Laas_age","M_minus_H"),at("age_difference","M_minus_H"))
  target <- c(0,at("evoC_age","M_minus_H"))
  bias <- delta/2
  shifted <- (m-bias)-(h+bias)

  # 2. Alternatively assume a single unknown fraction f of true H is
  # left protected in OxBS at both ages. Then observed H = (1-f) true H
  # and the corrected difference equals T - 2 observed H / (1-f).
  fraction <- delta/(delta+2*h)
  corrected <- t-2*h/(1-fraction)
  stopifnot(all(fraction>0 & fraction<1),all(abs(shifted-target)<1e-9),
            all(abs(corrected-target)<1e-9))
  data.frame(question,target,observed_difference=delta,oxbs_bias_points_per_sd=bias,
             fraction_remaining=fraction,after_shift=shifted,after_leakage=corrected)
}

# 3. The audit read a table exported with 12 significant digits. Show
# those values beside calculations retaining full precision. These are
# sensitivity thresholds under the two stated assumptions, not estimates
# of actual conversion bias or measured leakage from lambda controls.
full <- thresholds(main$estimate)
published <- thresholds(as.numeric(sprintf("%.12g",main$estimate)))
result <- rbind(data.frame(version="full",full),data.frame(version="12_digits",published))
print(result,digits=13)
write_precise(result,file.path(out,"oxidation_sensitivity.tsv"))
cat("Saved two sensitivity calculations in",out,"\n")
