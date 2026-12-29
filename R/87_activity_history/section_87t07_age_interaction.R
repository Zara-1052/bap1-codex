# 87_activity_history/section_87t07_age_interaction.R
# Do late and early reference elements move closer together at both ages?
# Unit: one high-to-low log2 mean ratio per acetylation library.
# Inputs: 87t02 fragments, 87t04 panel keys and depths, 87t05 tracks and 87t06 groups.
# Outputs: tables/library_values.tsv, effects.tsv, designs.rds, track_values.tsv, track_effects.tsv.
# Working directory: research/R
# Rscript 87_activity_history/section_87t07_age_interaction.R

suppressPackageStartupMessages(library(dplyr))
source("87_activity_history/history_counts.R")
source("87_activity_history/history_ratios.R")
samples <- read.delim(file.path(history_tables,"ac_samples.tsv"))
sites <- load_history("audit_sites")
groups <- load_history("history_groups")
series <- audit_pairs(groups,sites)
unique_counts <- as.matrix(load_history("matrix")[sites$full_row,samples$sample])
all_counts <- as.matrix(load_history("proper")[sites$full_row,samples$sample])
tracks <- load_history("track_means")$zero
stopifnot(identical(colnames(tracks),samples$sample))

# 1. Start with Frank's late and early elements. In a control library
# a negative log2 ratio means early is stronger than late. Estimate
# the mutant change within age, then the adult change minus P12.
late <- sites$panel=="frank" & sites$label=="Late"
early <- sites$panel=="frank" & sites$label=="Early"
late_mean <- colMeans(unique_counts[late,])
early_mean <- colMeans(unique_counts[early,])
ratio <- log2(late_mean/early_mean)
print(data.frame(samples[,c("sample","collection")],late_mean,early_mean,ratio))
primary <- age_effects(ratio,samples,TRUE)
print(primary)
designs <- lapply(split(samples,samples$stage),function(x) {
  design <- history_design(x$gt=="mut",x$collection)
  rownames(design) <- x$sample
  design
})
print(designs)
saveRDS(designs,file.path(history_tables,"designs.rds"))

# 2. Distinguish a peak-class difference from a difference between
# the two histories. Subtract the Zhao ratio within the same sample
# before fitting either genotype model.
frank <- series$history_all_measured_Frank[[1]]
zhao <- series$history_all_measured_Zhao[[1]]
frank_ratio <- pair_estimate(unique_counts,frank)
zhao_ratio <- pair_estimate(unique_counts,zhao)
direct <- frank_ratio-zhao_ratio
print(age_effects(direct,samples))

# 3. Vary the order of averaging, the pseudocount and the fragment
# filter. A 10% trimmed mean is defined only for the unweighted peaks.
estimates <- list()
for (filter_name in c("unique","all")) {
  signal <- if (filter_name=="unique") unique_counts else all_counts
  depth <- samples[[paste0("total_",filter_name)]]
  for (analysis in names(series)) {
    estimators <- c("RoM","MoL_p1","MoL_p0.5","MoL_cpm0.1")
    if (analysis=="frank_late_early") estimators <- c(estimators,"RoM_trim10")
    for (method in estimators) {
      value <- report_ratio(signal,series[[analysis]],method,depth)
      estimates[[length(estimates)+1L]] <- data.frame(filter=filter_name,analysis,
                                      estimator=method,sample=samples$sample,value)
    }
  }
}
library_values <- bind_rows(estimates)
stopifnot(max(abs(head(library_values$value,length(ratio))-ratio))<1e-12)
summarize_series <- function(x,show) {
  stopifnot(identical(x$sample,samples$sample))
  age_effects(x$value,samples,show)
}
effects <- library_values %>% group_by(filter,analysis,estimator) %>%
  group_modify(~summarize_series(.x,TRUE)) %>% ungroup()
write_precise(library_values,file.path(history_tables,"library_values.tsv"))
write_precise(effects,file.path(history_tables,"effects.tsv"))

# 4. Finally move to normalized heights in the same intervals. A
# pseudocount of 1 in this scale differs from one fragment per site.
track_series <- names(series)[grepl("late_early|minus_Zhao",names(series))]
track_values <- list()
for (analysis in track_series) {
  for (method in c("RoM","MoL_p0.25","MoL_p1")) {
    value <- report_ratio(tracks,series[[analysis]],method)
    track_values[[length(track_values)+1L]] <- data.frame(source="lab_bigwig",analysis,
                                      estimator=method,sample=samples$sample,value)
  }
}
heights <- bind_rows(track_values)
track_effects <- heights %>% group_by(source,analysis,estimator) %>%
  group_modify(~summarize_series(.x,FALSE)) %>% ungroup()
print(filter(track_effects,adjust=="collection",term=="interaction"))
write_precise(heights,file.path(history_tables,"track_values.tsv"))
write_precise(track_effects,file.path(history_tables,"track_effects.tsv"))
cat(nrow(effects),"fragment and",nrow(track_effects),"track comparisons in",history_tables,"\n")
