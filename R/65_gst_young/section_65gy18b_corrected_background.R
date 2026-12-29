# 65_gst_young/section_65gy18b_corrected_background.R
# How does restricting the reference to visible bases affect all three enrichment estimates?
# Unit    A library-specific assignment density in gains, losses and reference regions.
# Inputs  65gy17 visible widths and 65gy18 fragment-based enrichment,
#         plus the 65gy13 library-effect confidence intervals.
# Outputs 65_gst_young/tables/ enrichment_correction.tsv, corrected_bounds.tsv,
#         measured_ratios.tsv.
# From research/R in mariner_env run
# Rscript 65_gst_young/section_65gy18b_corrected_background.R

suppressPackageStartupMessages(library(dplyr))
source("65_gst_runs/input_tables.R")
source("65_gst_runs/fragment_sets.R")
young <- function(file) read_gst(file,young_tables)
counts <- gst_counts("adult","q15")
peaks <- young("adult_peak_sets.rds")
width <- young("adult_visible_bases.tsv.gz")
genome <- young("mask_totals.tsv")
first <- young("enrichment.tsv")
effects <- young("effects_aggregate.tsv")
lib <- read_gst("library_size.tsv")
stopifnot(identical(peaks$rid,gst_region("adult")$rid),identical(colnames(counts),lib$track))

# 1. Keep the original fragment counts. Change the area in the
# denominator of both densities, including the peak-set denominator.
# This removes the original inclusion of hard-masked sequence.
bases <- width$visible[match(peaks$rid,width$rid)]
stopifnot(!anyNA(bases))
reference <- genome$nonN[genome$collection=="autosomes"]
adjusted <- list()
for (label in c("lab_up","lab_down","lab_ns")) {
  keep <- peaks[[label]]
  selected <- colSums(counts[keep,])
  nonN <- sum(bases[keep])
  adjusted[[label]] <- data.frame(track=lib$track,site_set=label,n=selected,nonN=nonN,
                corrected=(selected/nonN)/(lib$frag_q15/reference))
}
estimate <- first %>% left_join(bind_rows(adjusted),by=c("track","site_set"),relationship="one-to-one") %>%
      mutate(inflation=enrichment/corrected)
summary <- estimate %>% group_by(site_set,grp,genotype) %>%
      summarise(original=mean(enrichment),visible=mean(corrected),inflation=mean(inflation),.groups="drop")
print(filter(summary,genotype=="ctrl"))
write_precise(estimate,file.path(young_tables,"enrichment_correction.tsv"))

# 2. Propagate both point and interval endpoints on the original
# library scale. Positive excess in controls is required to define
# the signal-specific ratio. Effects and CIs on the observed log
# scale remain untouched by this background model.
bounds <- young("background_bound.tsv") %>% left_join(
  summary %>% filter(genotype=="ctrl") %>% dplyr::select(site_set,run=grp,visible),
  by=c("site_set","run"),relationship="many-to-one") %>%
  mutate(mut_excess=visible*2^observed_log2-1,ctrl_excess=visible-1,
         corrected_log2=ifelse(ctrl_excess>0,log2(pmax(0,mut_excess)/pmax(0,ctrl_excess)),NA_real_),
         difference=corrected_log2-specific_log2)
print(filter(bounds,run=="P13"))
write_precise(bounds,file.path(young_tables,"corrected_bounds.tsv"))

# 3. The original 10–14% statement compares an upper estimate
# in P13 with an adult point. Keep this descriptive ratio distinct
# from the separate confidence intervals and from a ratio interval.
rows <- list()
for (adult in c("a250917","a250724","a260404")) {
  primary <- effects[effects$site_set=="lab_up" & effects$scale=="lib",]
  raw_p13 <- primary$rep_hi[primary$run=="P13"]
  raw_adult <- primary$effect[primary$run==adult]
  bound <- bounds[bounds$site_set=="lab_up",]
  hi <- bound[bound$run=="P13" & bound$which=="rep_hi",]
  point <- bound[bound$run==adult & bound$which=="point",]
  rows[[adult]] <- data.frame(adult,estimate=c("measured","all bases","visible bases"),
     p13_upper=c(raw_p13,hi$specific_log2,hi$corrected_log2),
     adult_point=c(raw_adult,point$specific_log2,point$corrected_log2))
}
ratios <- bind_rows(rows) %>% mutate(ratio=p13_upper/adult_point)
print(ratios)
write_precise(ratios,file.path(young_tables,"measured_ratios.tsv"))

cat("Saved corrected enrichment and direct calibration results in",young_tables,"\n")
