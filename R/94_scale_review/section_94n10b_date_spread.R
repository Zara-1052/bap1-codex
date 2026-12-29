# 94_scale_review/section_94n10b_date_spread.R
# Does the roughly 170-fold range describe individual libraries or date averages?
# Unit    A measured E. coli fraction in one adult library, then a date mean.
# Inputs  28v per-library counts for H2AK119ub and H3K27me1, 94n07 means.
# Outputs 94_scale_review/tables/{reference_spread,reference_dates,rounding}.tsv.
# From research/R run
# Rscript 94_scale_review/section_94n10b_date_spread.R

source("94_scale_review/scale_inputs.R")
d <- read_scale("per_library_log2.tsv","28_spike/tables/expansion")
d$fraction <- d$ecoli_pairs_masked/d$mouse_pairs_est
d$log_ratio <- log2(d$fraction)
print(d[c("library","collection_date","fraction")])

# 1. Pooling across dates conflates batch and animal variation.
# Keep the extrema with their identities, then estimate the between-
# date share of the variance of log2 fractions as a descriptive check.
summaries <- dates <- list()
for (group in c("both","H2AK119ub","H3K27me1")) {
  x <- if (group=="both") d else d[d$mark==group,]
  average <- aggregate(log_ratio~collection_date,x,mean)
  average$geometric_fraction <- 2^average$log_ratio
  dates[[group]] <- data.frame(group,average)
  fitted <- average$log_ratio[match(x$collection_date,average$collection_date)]
  between <- sum((fitted-mean(x$log_ratio))^2)
  total <- sum((x$log_ratio-mean(x$log_ratio))^2)
  summaries[[group]] <- data.frame(group,libraries=nrow(x),dates=nrow(average),
       minimum=x$library[which.min(x$fraction)],maximum=x$library[which.max(x$fraction)],
       individual_fold=max(x$fraction)/min(x$fraction),
       dates_fold=max(average$geometric_fraction)/min(average$geometric_fraction),
       eta_squared=between/total)
}
spread <- do.call(rbind,summaries)
print(spread)
save_scale(spread,"reference_spread.tsv")
save_scale(do.call(rbind,dates),"reference_dates.tsv")

# 2. Distinguish two successive decimal roundings in the review.
# A negative change of 0.16455 in magnitude becomes 0.165 to three
# places. A half-up reading of those digits gives a different final
# hundredth from rounding the unrounded estimate once.
changes <- subset(read_scale("reference_changes.tsv"),version=="historical")
value <- changes$mean_share
milli <- round(abs(value)*1000)
comparison <- data.frame(field=changes$field,value,rounded_three=sign(value)*milli/1000,
       two_steps=sign(value)*floor((milli+5)/10)/100,direct=round(value,2))
print(comparison)
save_scale(comparison,"rounding.tsv")
cat("Saved the three populations and display sensitivity in",tables,"\n")
