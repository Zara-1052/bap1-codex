# 97_explanations/historical/section_97ex20_old_summit_label.R
# Does the printed range over discovery splits follow the measured effects?
# Unit    Each of four discovery splits, in percentage points.
# Inputs  97ex15 unrounded summit estimates. Optional historical check.
# Outputs 97_explanations/historical/summit_labels.tsv and summit_label_impact.tsv.
# From research/R in mariner_env run   Rscript 97_explanations/historical/section_97ex20_old_summit_label.R

source("shared/precision.R")
out <- "97_explanations/historical"
splits <- read.delim("97_explanations/tables/summit_levels.tsv")
target_digits <- 2L

# 1. A possible route to the upper endpoint in the earlier prose is
# to round the magnitude first to three places, then to two. This
# calculation does not establish the original writer's rounding method.
summit <- splits[c("early","late","n","adult")]
summit$three_places <- round(summit$adult,3L)
summit$historical_display <- round(summit$three_places,target_digits)
summit$direct_display <- round(summit$adult,target_digits)
summit$changed <- summit$historical_display!=summit$direct_display
display <- function(x) sub("^-","−",sprintf("%.*f",target_digits,x))
summit$historical_label <- display(summit$historical_display)
summit$corrected_label <- display(summit$direct_display)
print(summit)
write_precise(summit,file.path(out,"summit_labels.tsv"))

# 2. The range describes four discovery choices. The reported
# estimate and age contrast use their unrounded point estimates.
impact <- data.frame(lower_old=min(summit$historical_display),upper_old=max(summit$historical_display),
     lower_direct=min(summit$direct_display),upper_direct=max(summit$direct_display),
     changed_labels=sum(summit$changed),
     changed_signs=sum(sign(summit$historical_display)!=sign(summit$direct_display)),
     adult=mean(splits$adult),early=mean(splits$P12),interaction=mean(splits$adult-splits$P12))
impact$printed <- paste(display(c(impact$lower_old,impact$upper_old)),collapse=" to ")
impact$corrected <- paste(display(c(impact$lower_direct,impact$upper_direct)),collapse=" to ")
print(impact)
write_precise(impact,file.path(out,"summit_label_impact.tsv"))
cat("Saved the historical label reconstruction and direct rounding in",out,"\n")
