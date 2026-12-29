# 97_explanations/section_97ex13_active_and_quiet.R
# Which H2AK119ub changes survive a common multiplier for a library?
# Unit    Adult library within date, then decile of control H3K27ac.
# Inputs  22e midpoint counts, 22h control-activity strata and
#         97c01 effective 50 bp track totals across readable DNA.
# Outputs 97_explanations/tables/ub_{libraries,dates,mean,activity}.tsv.
# From research/R in mariner_env run   Rscript 97_explanations/section_97ex13_active_and_quiet.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "97_explanations/tables"
measured <- read.delim("22_ubiquitin/tables/library_shares.tsv")
signal <- read.delim("97_chromatin_discussion/tables/percentile_libraries.tsv")
strata <- read.delim("22_ubiquitin/tables/temporal/level_strata.tsv")
panel <- read.delim("22_ubiquitin/tables/temporal/figure_panelD.tsv")

# 1. The two quiet classes are mutually exclusive with active sites.
# These are control annotations. Calling a bin quiet does not require
# that it have zero H2AK119ub. Count each fragment midpoint once.
ub <- measured %>% filter(mark=="H2AK119ubLate") %>%
  transmute(srr,public_name,date,genotype,readable_total,active=n_active,
    quiet=n_quiet_inter+n_quiet_genic,active_share=active/readable_total,
    quiet_share=quiet/readable_total,relative=log2(active/quiet))
libraries <- left_join(ub,signal[c("srr","date","genotype","readable","plain_RPKM")],
    by=c("srr","date","genotype"),relationship="one-to-one")
stopifnot(!anyNA(libraries),nrow(libraries)==nrow(signal),all(libraries$readable>0))
print(head(libraries[c("public_name","date","genotype","active_share","quiet_share","relative")]))
write_precise(libraries,file.path(out,"ub_libraries.tsv"))

# 2. At one date subtract the control mean log from the mutant mean
# log. A common change to both log shares cancels from their difference.
# The observed offset comes from the plotted track totals and may
# include processing before percentile matching at the earlier dates.
difference <- function(values,labels) mean(values[labels=="mut"])-mean(values[labels=="ctrl"])
dates <- libraries %>% group_by(date) %>% summarise(
    controls=sum(genotype=="ctrl"),mutants=sum(genotype=="mut"),
    active= difference(log2(active_share),genotype),
    quiet= difference(log2(quiet_share),genotype),response=difference(relative,genotype),
    offset=difference(log2(readable),genotype),
    shifted=(active+offset)-(quiet+offset),.groups="drop")
stopifnot(min(dates$controls,dates$mutants)>0,max(abs(dates$response-dates$shifted))<1e-12)
print(dates)
average <- dates %>% summarise(dates=n(),positive=sum(response>0),minimum=min(response),
     maximum=max(response),active=mean(active),quiet=mean(quiet),relative=mean(response),offset=mean(offset))
print(average)
write_precise(dates,file.path(out,"ub_dates.tsv"))
write_precise(average,file.path(out,"ub_mean.tsv"))

# 3. The gradient uses a different unit, a control acetylation peak.
# For a group defined by one adult control acetylation date, H2AK119ub
# uses all four adult dates in panel D. In the sensitivity, H2AK119ub
# also has held-out dates. Compare P12 in those same peak sets.
activity <- strata %>% filter(stratifier=="ctrl_ac_level_onedate") %>% group_by(q) %>%
  summarise(splits=n_distinct(split),early=mean(p12_ub),reserved=mean(ub_eff_heldout),.groups="drop") %>%
  inner_join(panel[c("q","ub")],by="q",relationship="one-to-one") %>%
  arrange(q) %>% mutate(earlier_decile=lag(ub),step=ub-earlier_decile)
print(as.data.frame(activity))
write_precise(activity,file.path(out,"ub_activity.tsv"))
cat("Saved individual dates, log2 ratios and activity deciles in",out,"\n")
