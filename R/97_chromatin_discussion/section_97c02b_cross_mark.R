# 97_chromatin_discussion/section_97c02b_cross_mark.R
# Are changes at the other mark’s peaks specific to those regions?
# Unit    A class of 50 bp bins within a pooled comparison, then a within-date peak and flank comparison.
# Inputs  24a BigWig integrals and 65k midpoint counts under the control regions defined in 65h.
# Outputs 97_chromatin_discussion/tables/cross_{pooled,shares,dates,means}.tsv.
# From research/R in mariner_env run
# Rscript 97_chromatin_discussion/section_97c02b_cross_mark.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "97_chromatin_discussion/tables"
dir.create(out,recursive=TRUE,showWarnings=FALSE)

tracks <- read.delim("24_scale/tables/track_totals.tsv")
counts <- read.delim("65_histones/02_crossmark/tables/midpoint_shares.tsv")
marks <- c("H3K27ac","H3K27me3")

# 1. The pooled track comparison uses the same broad control-defined
# classes as the H2AK119ub analysis. Compare the plotted heights and
# library shares. One takes the log after averaging, the other first.
pooled <- tracks %>% filter(mark %in% marks) %>%
    select(mark,genotype,track,readable,active,quiet,me3_only) %>%
    tidyr::pivot_longer(c(active,quiet,me3_only),names_to="class",values_to="height") %>%
    mutate(log_share=log2(height/readable)) %>%
    group_by(mark,class) %>% summarise(n_ctrl=sum(genotype=="ctrl"),n_mut=sum(genotype=="mut"),
      lab_scale_pooled=log2(mean(height[genotype=="mut"])/mean(height[genotype=="ctrl"])),
      share_scale_pooled=mean(log_share[genotype=="mut"])-mean(log_share[genotype=="ctrl"]),
      .groups="drop")
print(pooled)
write_precise(pooled,file.path(out,"cross_pooled.tsv"))

# 2. Use the separate 2022 target masks of 65h. At H3K27me3 peaks,
# count H3K27ac fragments and vice versa. Each numerator is a midpoint
# sum. The denominator comprises eligible autosomal fragments in the
# same library. Measure remote bins and the corresponding 5–20 kb
# flanks as alternatives to an interpretation specific to the target.
shares <- counts %>% filter(mark %in% marks) %>%
     select(sample,mark,genotype,date,run,mapq,total,ac_peak,me3_peak,flank_ac,flank_me3,remote) %>%
     mutate(target=ifelse(mark=="H3K27ac",me3_peak,ac_peak)/total,
          flank=ifelse(mark=="H3K27ac",flank_me3,flank_ac)/total,
          distant=remote/total,
          outside=1-ifelse(mark=="H3K27ac",ac_peak,me3_peak)/total)
stopifnot(!anyDuplicated(shares[c("sample","mapq")]))
print(filter(shares,sample=="H3K27acLateCtrl1"))
write_precise(shares,file.path(out,"cross_shares.tsv"))

# 3. Give dates equal weight. The difference from the remote
# effect is a log ratio of ratios. It can remain positive even
# when both the target and remote populations gain.
by_date <- shares %>% group_by(mark,mapq,date) %>%
   summarise(across(c(target,flank,distant,outside),
       ~log2(mean(.x[genotype=="mut"])/mean(.x[genotype=="ctrl"]))),.groups="drop") %>%
   rename(remote=distant,outside_own=outside) %>%
   mutate(excess_vs_flank=target-flank,excess_vs_remote=target-remote,
          excess_vs_closure=target-outside_own)
summary <- by_date %>% group_by(mark,mapq) %>%
    summarise(across(target:excess_vs_closure,mean),.groups="drop")
print(as.data.frame(summary))
write_precise(by_date,file.path(out,"cross_dates.tsv"))
write_precise(summary,file.path(out,"cross_means.tsv"))
cat("Saved pooled and date-specific reference comparisons in",out,"\n")

