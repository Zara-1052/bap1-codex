# 94_scale_review/section_94n08b_illustrative_values.R
# Can the rounded illustration be read as a precise per-genome estimate?
# Unit    One mean class contrast under one total-offset assumption.
# Inputs  94n06 track and E. coli dates, 94n07 mean log2 share changes.
# Outputs 94_scale_review/tables/{review_illustration.tsv,ratio_intervals.tsv}.
# From research/R run
# Rscript 94_scale_review/section_94n08b_illustrative_values.R

source("94_scale_review/scale_inputs.R")
offsets <- read_scale("scale_by_date.tsv")
changes <- subset(read_scale("reference_changes.tsv"),field!="quiet")
coverage <- subset(read_scale("contrasts.tsv","28_spike/tables/expansion"),mark=="H2AK119ub" & unit=="date")

# 1. The first illustration labels its three columns with rounded
# input values. Compare using those values literally with using the
# four-date estimates and the full logarithm of 1.5.
scales <- data.frame(scenario=c("lab","E. coli","1.5-fold total"),
      printed=c(-.28,.225,.58),verifier=c(-.276,.225,log2(1.5)),
      full=c(mean(offsets$lab),mean(offsets$ecoli),log2(1.5)))
print(scales)
result <- do.call(rbind,lapply(seq_len(nrow(changes)),function(i) {
  s <- changes$mean_share[i]
  data.frame(version=changes$version[i],field=changes$field[i],share=s,break_even=-s,
       scales,literal=s+scales$printed,secondary=s+scales$verifier,from_data=s+scales$full)
}))
# A rounded 1.17-fold bacterial ratio has logarithm 0.22651. The
# original four-date value is 0.22518. Distinguish those two inputs.
result$from_ratio <- ifelse(result$scenario=="E. coli",result$share+log2(round(coverage$ratio,2)),NA_real_)
print(subset(result,version=="historical"))
save_scale(result,"review_illustration.tsv")

# 2. Across this uncertainty interval a gain or loss is sign-stable
# only when both endpoints yield the same sign. The interval covers
# the reaction ratio alone. Share uncertainty is not incorporated.
interval <- transform(changes,lower=mean_share+coverage$lo,upper=mean_share+coverage$hi)
interval$changes_sign <- with(interval,lower<=0 & upper>=0)
print(subset(interval,version=="both"))
save_scale(interval,"ratio_intervals.tsv")
cat("Saved both tables of conditional illustrations in",tables,"\n")
