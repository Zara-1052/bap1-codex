# 65_gst_runs/section_65gc05b_peer_ranges.R
# Do all three ways to measure peak strength lead to the same replication decision?
# Unit    One age comparison and its 60 single-versus-pair controls
# Inputs  65gc05 observed within-decile slopes and same-age comparison slopes
# Outputs 65_gst_runs/tables/{peer_maxima,peer_ranges}.tsv
# From research/R in mariner_env run   Rscript 65_gst_runs/section_65gc05b_peer_ranges.R

suppressPackageStartupMessages(library(dplyr))
source("65_gst_runs/input_tables.R")
observed <- read_gst("partial_slopes.tsv")
same_age <- read_gst("peer_slopes.tsv")

# 65gc05b.1  Give the April comparison and every same-age comparison
# the same strength definition. First look at the seven young mutant
# samples used to measure peak strength for the controls.
example <- same_age %>% filter(genotype=="ctrl",coordinates=="historical",strength=="otheryoung")
print(head(arrange(example,desc(slope)),3))
maxima <- same_age %>% group_by(genotype,coordinates,strength) %>%
  summarise(comparisons=n(),negative=min(slope),positive=max(slope),.groups="drop") %>%
  left_join(select(observed,genotype,coordinates,strength,n,partial_slope,null_partial_slope_max),
            by=c("genotype","coordinates","strength"),relationship="one-to-one") %>%
  mutate(gap=partial_slope-positive,exceeds=gap>0)
stopifnot(nrow(maxima)==nrow(observed),all(maxima$comparisons==60L),
          all(maxima$positive==maxima$null_partial_slope_max))
print(filter(maxima,coordinates=="historical"))
write_precise(maxima,file.path(run_tables,"peer_maxima.tsv"))

# 65gc05b.2  Summarize the extrema over all three reference definitions
# The range compares maximum *positive* slopes. The null with the
# greatest negative magnitude answers a different question. Retain
# that minimum separately in the preceding table.
summarize_maxima <- function(x) {
  x %>% group_by(genotype,coordinates) %>%
    summarise(proxies=n(),min_observed=min(partial_slope),max_observed=max(partial_slope),
      reference_at_min=strength[which.min(positive)],min_positive_maximum=min(positive),
      reference_at_max=strength[which.max(positive)],max_positive_maximum=max(positive),
      min_gap=min(gap),all_exceed=all(exceeds),.groups="drop")
}
complete <- summarize_maxima(maxima)
stopifnot(all(complete$proxies==3L))
# The abbreviated control range can be recovered by omitting the
# young-only proxy. This diagnostic cannot establish the cause.
short <- summarize_maxima(filter(maxima,strength!="otheryoung"))
ranges <- bind_rows(all_three=complete,without_young_only=short,.id="subset")
print(filter(ranges,coordinates=="historical"))
write_precise(ranges,file.path(run_tables,"peer_ranges.tsv"))
cat("Saved the same-age envelopes and strength-adjusted comparisons in",run_tables,"\n")
