# 29_visibility/section_29v19_thresholded_responses.R
# Are newly acquired H3K27me3 peaks common in the higher H3K36me2 group?
# Unit    one adult event per active summit under the fixed 29v16 weights
# Inputs  29r18 adult direction, level and new-peak labels, 29l0 visibility and 29v16 weights
# Outputs 29_visibility/tables/ k36_metrics_center_events.tsv and weighted_peak_examples.tsv.gz
# From research/R in mariner_env run
# Rscript 29_visibility/section_29v19_thresholded_responses.R

library(data.table)
setDTthreads(1L)
source("29_visibility/scale_responses.R")
source("29_visibility/weighted_events.R")
d <- as.data.table(readRDS("29_polycomb/tables/connected/four_input.rds")$sites)
labels <- fread("29_raw/tables/precision/raw_adult_site_map30.tsv.gz")
assignments <- reference_weights("center")
events <- c("gain","loss","new_site","untested","above","below","uncertain")

# 29v19.1  Keep untested windows in the full denominator ----
# Gain and loss are calls on the genotype difference. Above and
# below compare mutant levels with the calibrated reference.
# Peak acquisition is a separate region-level event.
outside <- labels[!d,on="landmark"]
z <- labels[match(d$landmark,landmark)]
stopifnot(identical(z$chrom,d$chrom),all(z$center==d$center),!anyDuplicated(z$landmark))
print(colSums(z[,..events]))
cat(nrow(outside),"adult labels outside the primary cohort\n")
draws <- chromosome_draws(d$chrom)

# 29v19.2  Follow one event through its weighted contribution ----
# The number of contributing events can exceed the number of
# unique summits because a site can be assigned differently
# across training splits. Use the arm-specific mass each time.
rows <- examples <- list()
for (id in names(assignments)) {
  panel <- assignments[[id]]
  stopifnot(identical(panel$landmark,d$landmark))
  w <- as.matrix(panel[,.(upper,lower)])
  for (endpoint in events) {
    stamp <- cbind(panel[1L,..scale_fields],event=endpoint)
    result <- weighted_event(d,w,z[[endpoint]],stamp,draws)
    rows[[length(rows)+1L]] <- result$results
    if (endpoint=="new_site") examples[[id]] <- result$sites
  }
}
estimates <- rbindlist(rows)
support <- rbindlist(examples)
print(head(support[driver=="usual"][order(-fraction_high)],3L))
print(estimates[event=="new_site",.(driver,baseline,high_fraction,low_fraction,diff,ratio,ratio_low,ratio_high)])
write_precise(estimates,file.path(out,"k36_metrics_center_events.tsv"))
write_precise(support,file.path(out,"weighted_peak_examples.tsv.gz"))
cat("Saved",nrow(estimates),"weighted outcomes and",nrow(support),"event contributions in",out,"\n")
