# 97_chromatin_discussion/section_97c01_percentile_shift.R
# How much of the May 2025 shift arose during the final percentile normalization?
# Unit    One processed H2AK119ub library, then a mutant–control difference per date.
# Inputs  24e and 24f masks, quantiles, counted bins and fragment support, 29pm03 integrated BigWigs.
# Outputs tables/percentile_libraries.tsv, may_totals.tsv, date_offsets.tsv, predicted_offsets.tsv and percentile_tail.tsv.
# From research/R in mariner_env run
# Rscript 97_chromatin_discussion/section_97c01_percentile_shift.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "97_chromatin_discussion/tables"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
trace <- "24_scale/tables/trace"
read_trace <- function(name) read.delim(file.path(trace,paste0(name,".tsv")))
key <- read_trace("version_hashes") %>% select(lib,genotype,date,srr)
quantiles <- read_trace("quantiles")
sums <- read_trace("class_sums")
tracks <- read.delim("29_parmar_method/tables/track_totals.tsv")
latest <- "2025-05-14"

# 1. A retained 50 bp bin can be zero in a particular sample.
# Only bins with zero coverage in every library are excluded by this
# part of the rule. The first input supplies the target percentile.
input <- quantiles %>% filter(type=="input") %>%
    select(lib,n_bins_kept,frac_kept_zero,p99_input=z99)
plotted <- quantiles %>% filter(type=="rnorm") %>% select(lib,p99_plotted=z99)
missing <- anti_join(key,input,by="lib")
stopifnot(!nrow(missing),nrow(key)==12L,!anyDuplicated(key$lib))
libraries <- left_join(key,input,by="lib",relationship="one-to-one") %>%
    left_join(plotted,by="lib",relationship="one-to-one") %>%
    mutate(plain_RPKM=date==latest,
           zeros=round(n_bins_kept*frac_kept_zero),
           normalizing_factor=p99_input/p99_input[lib=="Ctrl1"],
           multiplier=1/normalizing_factor)
# Three quantities need separate names. The rule multiplies unrounded
# heights. The total and bin ratios use already rounded output heights.
# Test one additional display convention on the measured ratio by
# rounding to four places then rounding decimal ties upward to three.
ratios <- read_trace("chr19_ratios") %>% select(lib,chr19_median=median_gt3)
paired <- tracks %>% select(lib,source,T_readable) %>%
  tidyr::pivot_wider(names_from=source,values_from=T_readable) %>%
  mutate(measured_ratio=percentile/rpkm_input)
libraries <- libraries %>% left_join(ratios,by="lib",relationship="one-to-one") %>%
  left_join(paired,by="lib",relationship="one-to-one") %>%
  mutate(measured_4places=round(measured_ratio,4),
         measured_half_up=floor((round(measured_ratio*1e4)+5)/10)/1000,
         measured_direct=round(measured_ratio,3))
stopifnot(all(libraries$zeros>0),all(libraries$plain_RPKM==!is.na(libraries$rpkm_input)))
print(libraries %>% filter(plain_RPKM) %>%
    select(lib,p99_input,p99_plotted,multiplier,measured_ratio,chr19_median))

# 2. May is the only date whose final inputs were plain RPKM.
# First compute geometric means of integrated tracks as in 29pm09.
# Also keep the ratio of arithmetic means, which is a different statistic.
contrast <- function(values,genotype) {
  a <- values[genotype=="mut"]
  b <- values[genotype=="ctrl"]
  stopifnot(length(a)>0L,length(b)>0L,all(values>0))
  mean(log2(a))-mean(log2(b))
}
may <- inner_join(tracks,filter(key,date==latest),by="lib",relationship="many-to-one")
may_totals <- may %>% tidyr::pivot_longer(c(T_all,T_readable),names_to="scope",values_to="signal") %>%
   group_by(scope,source) %>%
   summarise(control=exp(mean(log(signal[genotype=="ctrl"]))),
             mutant=exp(mean(log(signal[genotype=="mut"]))),
             log2_ratio=contrast(signal,genotype),
             pooled=log2(mean(signal[genotype=="mut"])/mean(signal[genotype=="ctrl"])),
             .groups="drop") %>%
   group_by(scope) %>% mutate(percent=100*(2^log2_ratio-1),
             added_log2=log2_ratio-log2_ratio[source=="rpkm_input"],
             percent_after_rounding=100*(2^round(log2_ratio,3)-1)) %>% ungroup()
# Keep the alternative percentage computed after rounding the log2 value.
# It can differ in the last displayed decimal from direct conversion.
print(as.data.frame(may_totals))

# 3. The across-date offset compares the plotted mutant and control
# totals on the readable autosomes. Each collection contributes once.
classes <- c("quiet_inter","quiet_genic","flank","ub_other","active","bivalent","me3_only")
depth <- sums %>% filter(type %in% c("rnorm","frag_all","frag_q30u")) %>%
  mutate(readable=rowSums(pick(all_of(classes)))) %>%
  left_join(key,by="lib",relationship="many-to-one")
# Bin sums in 24e and the corresponding signal integrals in 29pm03
# differ by the measured bin width, in base pairs.
libraries <- libraries %>%
    left_join(filter(depth,type=="rnorm") %>% select(lib,readable),by="lib",relationship="one-to-one") %>%
    mutate(width_bp=percentile/readable)
stopifnot(max(abs(libraries$width_bp-50))<1e-10)
dates <- depth %>% filter(type=="rnorm") %>% group_by(date) %>%
    summarise(n_ctrl=sum(genotype=="ctrl"),n_mut=sum(genotype=="mut"),
              offset=contrast(readable,genotype),
              ratio_of_means=log2(mean(readable[genotype=="mut"])/mean(readable[genotype=="ctrl"])),
              .groups="drop")
dates$percent <- 100*(2^dates$offset-1)
print(dates)
overall <- mean(dates$offset)
cat(sprintf("Equal-date mean %+.6f log2, equivalent to %+.3f%%\n",overall,100*(2^overall-1)))

# 4. The earlier prediction divided the 99th percentile by the number
# of fragments. Longer fragments can cover more bins. Recalculate the
# prediction using total readable bin coverage, keeping both answers.
fragment <- depth %>% filter(type!="rnorm") %>%
    left_join(select(quantiles,type,lib,z99),by=c("type","lib"),relationship="one-to-one")
by_date <- fragment %>% group_by(date,type) %>%
    summarise(per_fragment= -contrast(z99/n_fragments,genotype),
              per_coverage= -contrast(z99/readable,genotype),.groups="drop") %>%
    left_join(select(dates,date,offset),by="date",relationship="many-to-one")
prediction <- by_date %>% group_by(type) %>%
    summarise(observed=mean(offset),per_fragment=mean(per_fragment),per_coverage=mean(per_coverage),
              .groups="drop")
print(prediction)

# 5. Count ties at or above the percentile. The H3K27me3-only
# territories come from controls. The DiffBind gain calls reuse the
# assayed H2AK119ub libraries and overlap those territories.
old <- read_trace("threshold_location")
restored <- read.delim("23_peak_coordinates/tables/24_scale/trace/threshold_location.tsv")
tails <- bind_rows(as_read=old,workbook=restored,.id="peak_start") %>%
    filter(type=="rnorm",selection=="top1pct") %>%
    select(peak_start,lib,n_bins,n_me3_only,n_ub_up) %>%
    left_join(select(libraries,lib,genotype,n_bins_kept),by="lib",relationship="many-to-one") %>%
    mutate(tail_percent=100*n_bins/n_bins_kept,
           me3_percent=100*n_me3_only/n_bins,gain_percent=100*n_ub_up/n_bins)
print(tails %>% group_by(peak_start,genotype) %>%
      summarise(across(c(me3_percent,gain_percent),list(min=min,max=max)),.groups="drop"))
write_precise(libraries,file.path(out,"percentile_libraries.tsv"))
write_precise(may_totals,file.path(out,"may_totals.tsv"))
write_precise(dates,file.path(out,"date_offsets.tsv"))
write_precise(by_date,file.path(out,"prediction_by_date.tsv"))
write_precise(prediction,file.path(out,"predicted_offsets.tsv"))
write_precise(tails,file.path(out,"percentile_tail.tsv"))
cat("Saved",nrow(libraries),"library identities, dates, denominators and tail fractions in",out,"\n")
