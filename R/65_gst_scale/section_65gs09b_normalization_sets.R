# 65_gst_scale/section_65gs09b_normalization_sets.R
# Which cohort best explains the observed GST divisors, and how much is set by gain windows?
# Unit    A candidate normalization set, or one run within that set.
# Inputs  65gs05 factors, 65gs06 percentile and mask tables, 65gs09a native totals.
# Outputs 65_gst_scale/tables/ percentile_set_test.tsv, reference_candidates.tsv,
#         p99_upmask.tsv, p99_upmask_tracks.tsv, p99_checks.tsv, p99_alternatives.tsv,
#         x_peak_influence.tsv and bigwig_offsets.tsv.
# From research/R in mariner_env run
# Rscript 65_gst_scale/section_65gs09b_normalization_sets.R

suppressPackageStartupMessages(library(dplyr))
source("65_gst_scale/signal_grid.R")
source("65_gst_scale/histograms.R")
factors <- read_scale("percentile_factors.tsv")
observed <- read_scale("percentile_groupings.tsv")
masks <- read_scale("p99_by_mask.tsv")
totals <- read_scale("native_totals.tsv")
lib <- gst_libraries()
np <- reticulate::import("numpy",convert=FALSE)

# 1. A reference can rescale every member of a set by the same
# constant. Compare relative divisors for each possible reference.
# Use the smallest maximum absolute log2 discrepancy. The audit
# takes the first member if more than one attains that minimum.
types <- observed %>% distinct(grouping,group)
bounds <- alternatives <- list()
for (i in seq_len(nrow(types))) {
  group <- observed[observed$grouping==types$grouping[i] & observed$group==types$group[i],]
  input <- group[group$kind=="norm",]
  normalized <- group[group$kind=="rnorm",]
  stopifnot(identical(input$track,normalized$track))
  nf <- factors$nf_obs[match(input$track,factors$track)]
  error <- vapply(seq_along(nf),function(j) {
    expected <- input$p99/input$p99[j]
    max(abs(log2(expected/(nf/nf[j]))))
  },0)
  selected <- which.min(error)
  alternatives[[i]] <- data.frame(grouping=types$grouping[i],group=types$group[i],
        reference=input$track,max_abs_log2_error=error,selected=seq_along(nf)==selected)
  bounds[[i]] <- data.frame(grouping=types$grouping[i],group=types$group[i],n_set=nrow(input),
        best_reference=input$track[selected],max_abs_log2_error_relative_nf=error[selected],
        rnorm_p99_min=min(normalized$p99),rnorm_p99_max=max(normalized$p99))
}
fits <- bind_rows(bounds)
print(fits)
write_precise(fits,file.path(scale_tables,"percentile_set_test.tsv"))
write_precise(bind_rows(alternatives),file.path(scale_tables,"reference_candidates.tsv"))

# 2. Check three predictions directly on the rescaled adult tracks.
# If the set is correct, the output p99 should be constant. Keep
# every member, including the April pair missing in February.
checks <- observed %>% filter(kind=="rnorm") %>% mutate(set=case_when(
    grouping=="adult_all" & group=="adult" ~ "adult16",
    grouping=="adult_fall2025" & group=="fall2025" ~ "diffbind14",
    grouping=="batch" & group=="250917" ~ "b250917",TRUE ~ NA_character_)) %>%
  filter(!is.na(set)) %>% dplyr::select(set,track,kept_bins,p99)
print(checks %>% group_by(set) %>% summarise(n=n(),minimum=min(p99),maximum=max(p99)))
write_precise(checks,file.path(scale_tables,"p99_checks.tsv"))

# 3. Whole-autosome totals check that the inferred multiplier acts
# on the complete track. Compare log2 ratios of arithmetic means,
# separately from a difference of mean log2 heights.
adults <- lib[lib$stage=="adult",]
select <- list("250724"=adults$batch=="250724","250917"=adults$batch=="250917",
    "260404"=adults$batch=="260404","7v7_diffbind14"=adults$batch!="260404",
    "8v8_all"=rep(TRUE,nrow(adults)))
input <- subset(totals,kind=="norm")
rescaled <- subset(totals,kind=="rnorm")
adults$norm <- input$whole_total[match(adults$track,input$track)]
adults$rnorm <- rescaled$whole_total[match(adults$track,rescaled$track)]
offsets <- list()
for (name in names(select)) {
  d <- adults[select[[name]],]
  raw <- log2_group_ratio(d$norm,d$genotype)
  after <- log2_group_ratio(d$rnorm,d$genotype)
  offsets[[name]] <- data.frame(batch=name,log2_mut_ctrl_norm=raw,log2_mut_ctrl_rnorm=after,
        percentile_minus_rpkm=after-raw)
}
pooled <- subset(totals,kind=="pooled")
offsets$pooled <- data.frame(batch="pooled_tracks",log2_mut_ctrl_rnorm=log2_group_ratio(pooled$whole_total,pooled$genotype))
print(bind_rows(offsets))
write_precise(bind_rows(offsets),file.path(scale_tables,"bigwig_offsets.tsv"))

# 4. Remove the bins directly touched by adult gains or by all
# February windows. Distinguish the first autosomal masks from the
# later masks including X, and both from the manual-end variant.
# The independent calculation stored its p99 vector as float32.
# Keep that arithmetic path and the full double precision estimate.
single <- function(x) np$array(x,dtype="float32")
back <- function(x) as.numeric(reticulate::py_to_r(x))
float_mean <- function(x) np$mean(single(x))
records <- list()
for (variant in unique(masks$variant)) {
  d <- masks[masks$variant==variant,]
  stopifnot(identical(d$track,adults$track),length(unique(d$kept_bins))==1L)
  d$nf <- factors$nf_obs[match(d$track,factors$track)]
  nf_single <- back(np$divide(single(d$p99),single(d$p99[1])))
  log_single <- back(np$log2(single(d$p99)))
  for (batch in unique(d$batch)) {
    use <- d$batch==batch
    ctrl <- use & d$genotype=="ctrl"
    mut <- use & d$genotype=="mut"
    before <- log2_group_ratio(adults$norm[use],d$genotype[use])
    after <- log2_group_ratio(adults$norm[use]/nf_single[use],d$genotype[use])
    delta <- back(np$subtract(float_mean(log_single[ctrl]),float_mean(log_single[mut])))
    records[[paste(variant,batch)]] <- data.frame(variant,batch,kept_bins=d$kept_bins[1],
         imposed_offset_log2=after-before,imposed_offset_geometric=delta,
         offset_imposed_log2=mean(log2(d$p99[ctrl]))-mean(log2(d$p99[mut])),
         offset_from_observed_nf=mean(log2(d$nf[ctrl]))-mean(log2(d$nf[mut])))
  }
}
scales <- bind_rows(records)
original <- c("lab_rule","minus_UP_windows_withX","minus_all_windows_withX")
first <- scales %>% filter(variant %in% original) %>% mutate(variant=sub("_withX$","",variant))
per_track <- masks %>% filter(variant %in% original) %>%
  mutate(variant=sub("_withX$","",variant),nf_obs=factors$nf_obs[match(track,factors$track)])
print(first)
x <- masks %>% filter(variant %in% c("lab_rule","minus_all_windows","minus_all_windows_withX")) %>%
  dplyr::select(track,variant,p99) %>% tidyr::pivot_wider(names_from=variant,values_from=p99) %>%
  mutate(log2_withX_minus_aut=log2(minus_all_windows_withX/minus_all_windows))
print(filter(x,log2_withX_minus_aut!=0))
write_precise(x,file.path(scale_tables,"x_peak_influence.tsv"))
write_precise(first,file.path(scale_tables,"p99_upmask.tsv"))
write_precise(per_track,file.path(scale_tables,"p99_upmask_tracks.tsv"))
write_precise(scales,file.path(scale_tables,"p99_alternatives.tsv"))
cat("Saved grouping tests and mask-specific log2 offsets in",scale_tables,"\n")
