# 97_chromatin_discussion/section_97c04_domain_references.R
# Why does the apparent domain loss reverse when the comparator is local?
# Unit    Control H3K27me3 peaks or quiet windows matched by starting density, genomic date and mask.
# Inputs  24j six held-out comparisons and 28a–b regional counts with historical and corrected masks.
# Outputs tables/density_splits.tsv, comparable_density.tsv, local_domains.tsv and domain_support.tsv.gz.
# From research/R in mariner_env run
# Rscript 97_chromatin_discussion/section_97c04_domain_references.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "97_chromatin_discussion/tables"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
density_dirs <- c(original="24_scale/tables/heldout",
                  workbook="23_peak_coordinates/tables/24_scale/heldout")
peak_dirs <- c(original="28_specificity/tables",
               workbook="23_peak_coordinates/tables/28_specificity")
comparisons <- c("me3_all vs quiet_strict5","me3_all vs quiet_heldout_mutpeaks")
minimum <- 100L
deciles <- 4:7

# 1. Two dates select windows with similar starting H2AK119ub per
# 50 bp bin or per readable base. Two other dates measure the change.
# The strict filter can exclude a region using all peak calls. The
# held-out filter limits mutant peak exclusions to the selection dates.
splits <- bind_rows(lapply(density_dirs,function(directory) {
  read.delim(file.path(directory,"split_effects.tsv"))
}),.id="start_rule") %>%
    filter(scale=="midpoint",comparison %in% comparisons,decile %in% deciles) %>%
    mutate(supported=n_me3>=minimum & n_quiet>=minimum,
           domain_minus_quiet=ros_me3-ros_quiet)
print(head(select(splits,start_rule,density,decile,n_me3,n_quiet,
                  ros_me3,ros_quiet,domain_minus_quiet)))
support <- splits %>% filter(supported) %>%
  group_by(start_rule,density,comparison,decile) %>%
  summarise(n_splits=n_distinct(selection_dates),
            log2_change=mean(domain_minus_quiet),.groups="drop")
# Match panel C exactly. Its range is over specifications and deciles
# having all six splits, not a confidence interval for a single estimate.
density <- support %>% filter(n_splits==6L) %>%
    mutate(percent=100*(2^log2_change-1))
print(density %>% group_by(start_rule) %>%
  summarise(n=n(),min_log2=min(log2_change),max_log2=max(log2_change),
            min_percent=min(percent),max_percent=max(percent)))

# 2. For a given domain the local reference uses quiet sequence within
# 250 kb, omitting the domain and 5 kb at each end. Require 20 kb of
# quiet sequence. T is average abundance per 10 million fragments
# over the eight genotype-by-date pools. Inspect the first domain.
peaks <- as.data.frame(readRDS(file.path(peak_dirs[1],"local/peaks_me3.rds")))
dates <- as.data.frame(readRDS(file.path(peak_dirs[1],"pools/local_dates.rds")))
inspect <- paste0(c("m_","c_","off_local250_"),dates$date[1])
print(peaks[1,c("chrom","start","end","T","localq_bins_local250",inspect)])
# Use the count ratio of the entire eligible set. Averaging log ratios
# from individual domains would give a sparse peak the same weight as
# a peak with thousands of molecules.
local_check <- function(root,release,minimum) {
  d <- as.data.frame(readRDS(file.path(root,release,"peaks_me3.rds")))
  input <- readRDS(file.path(root,"pools",paste0(release,"_dates.rds")))
  has_local <- d$localq_bins_local250>=400
  for (date in input$date)
    stopifnot(all(has_local==is.finite(d[[paste0("off_local250_",date)]])))
  ok <- !d$cre & d$T>=minimum & has_local
  selected <- d[ok,]
  rows <- lapply(seq_len(nrow(input)),function(i) {
    stamp <- input$date[i]
    mut <- selected[[paste0("m_",stamp)]]
    control <- selected[[paste0("c_",stamp)]]
    local <- selected[[paste0("off_local250_",stamp)]]
    expected <- control*(input$N_mut[i]/input$N_ctrl[i])*2^local
    data.frame(date=stamp,release,min_abundance=minimum,n=nrow(selected),
               control=sum(control),observed=sum(mut),expected=sum(expected),
               domain_vs_local=log2(sum(mut)/sum(expected)))
  })
  list(effects=bind_rows(rows),membership=data.frame(
       d[c("chrom","start","end","T","localq_bins_local250")],has_local,ok))
}

# 3. The discussion quoted a direction at the domain-set level.
# Retain the main threshold of ten, the unrestricted set and the
# threshold of 25 from the original sensitivity checks. Each uses
# the original masks and their corrected counterparts separately.
local <- support_rows <- list()
for (version in names(peak_dirs)) for (release in c("local","corrected")) {
  for (min_T in c(0,10,25)) {
    record <- local_check(peak_dirs[[version]],release,min_T)
    local[[length(local)+1L]] <- data.frame(start_rule=version,record$effects)
    if (min_T==10) support_rows[[length(support_rows)+1L]] <-
        data.frame(start_rule=version,release,record$membership)
  }
}
results <- bind_rows(local)
print(filter(results,start_rule=="original",release=="local",min_abundance==10))
write_precise(splits,file.path(out,"density_splits.tsv"))
write_precise(density,file.path(out,"comparable_density.tsv"))
write_precise(results,file.path(out,"local_domains.tsv"))
write_precise(bind_rows(support_rows),file.path(out,"domain_support.tsv.gz"))
cat("Saved membership, denominators and contrasts in",out,"\n")
