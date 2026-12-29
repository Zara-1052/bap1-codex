# 28_spike/section_28v_calendar_contrasts.R
# Under the assumption of equal calibration input on a date, what
# mutant change in mouse yield is supported across dates?
# Unit: a within-date genotype difference for H2AK119ub or H3K27me1.
# Inputs: 28n expansion roster and 28r competitive counts.
# Outputs: tables/expansion/ library ratios, date and suffix effects,
# date-adjusted fits, spread and uncertainty on both ratio scales.
# Working directory: research/R
# Rscript 28_spike/section_28v_calendar_contrasts.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("25_assays/date_intervals.R")
source("28_spike/calibrated_ratios.R")
root <- "28_spike/tables"
out <- file.path(root,"expansion")
dir.create(out,showWarnings=FALSE)
samples <- fread(file.path(root,"input/expansion_libraries.tsv"),na.strings="NA")
signals <- fread(file.path(root,"competitive/connected/expansion/library_summary.tsv"),
                 colClasses=list(character="collection_date"))
stopifnot(!anyDuplicated(samples$library),setequal(samples$library,signals$library))
signals[samples,on="library",c("run","route","spots"):=list(i.run,i.route,i.spots)]
signals[,suffix:=as.integer(sub("^.*(Ctrl|Mut)","",library))]

# 28v.1  Trace a single date contrast to its calibration denominator ----
# The mouse count estimates all trimmed pairs using the observed
# concordance rate in 28q. The bacterial count keeps duplicates.
# Counting SE here covers only the bacterial numerator.
signals[,ecoli_fraction_of_mouse:=ecoli_pairs_masked/mouse_pairs_est]
signals[,log2_mouse_over_ecoli:=log2(mouse_pairs_est/ecoli_pairs_masked)]
signals[,count_se_log2:=1/(log(2)*sqrt(ecoli_pairs_masked))]
signals[,total_mouse_depth_est:=spots*mouse_concordant_rate]
one <- signals[mark=="H2AK119ub" & collection_date=="2024-07-25"]
print(one[,.(library,mouse_pairs_est,ecoli_pairs_masked,log2_mouse_over_ecoli,count_se_log2)])
delta <- mean(one[genotype=="mut",log2_mouse_over_ecoli])-mean(one[genotype=="ctrl",log2_mouse_over_ecoli])
cat("July 2024 mutant minus control",delta,"log2, ratio",2^delta,"\n")
columns <- c("library","mark","genotype","collection_date","sex","run","route","spots","trimmed_pairs",
         "mouse_concordant_rate","mouse_pairs_est","ecoli_pairs","ecoli_pairs_masked","ecoli_unique_masked",
         "ecoli_per_million_input","ecoli_fraction_of_mouse","log2_mouse_over_ecoli","count_se_log2","total_mouse_depth_est")
ordered <- signals[order(mark,collection_date,genotype,suffix),..columns]
write_precise(ordered,file.path(out,"per_library_log2.tsv"))

# 28v.2  Compare independent dates with the post hoc numbered pairs ----
# Four dates enter the ub comparison, two the me1 comparison. Six and
# four suffix pairs respectively share those dates. Keep both designs.
dates <- date_differences(signals)
pairs <- suffix_pairs(signals)
print(dates)
print(pairs)
stopifnot(all(pairs$sex_ctrl==pairs$sex_mut))
write_precise(dates,file.path(out,"date_differences.tsv"))
write_precise(pairs,file.path(out,"suffix_pairs.tsv"))
spread <- signals[,.(n=.N,mean=mean(log2_mouse_over_ecoli),sd=sd(log2_mouse_over_ecoli),
       min=min(log2_mouse_over_ecoli),max=max(log2_mouse_over_ecoli),
       range=diff(range(log2_mouse_over_ecoli))),by=.(mark,genotype)]
write_precise(spread,file.path(out,"replicate_spread.tsv"))

# 28v.3  Compare date weights and inspect each conditional design ----
# For the weighted variant, precision is proportional to the inverse
# of 1/n_ctrl + 1/n_mut within each date. Enumerate all sign changes
# for the unweighted effect. A t test is a separate, model-based check.
summary <- models <- exact <- intervals <- list()
for (name in unique(signals$mark)) {
  d <- signals[mark==name]
  by_date <- dates[mark==name]
  control <- spread[mark==name & genotype=="ctrl"]
  mutant <- spread[mark==name & genotype=="mut"]
  pooled <- sqrt(((control$n-1)*control$sd^2+(mutant$n-1)*mutant$sd^2)/(nrow(d)-2))
  result <- date_fit(d)
  models[[name]] <- result
  date <- mean_ratio(by_date$diff_log2_mut_minus_ctrl)
  pair <- mean_ratio(pairs[mark==name,diff_log2_mut_minus_ctrl])
  weights <- by_date$n_ctrl*by_date$n_mut/(by_date$n_ctrl+by_date$n_mut)
  exact[[name]] <- date_inference(by_date$diff_log2_mut_minus_ctrl,weights,
                  paste0("spike ",name,": date mut-ctrl log2(mouse/E.coli)"))
  intervals[[name]] <- cbind(mark=name,unit=c("date","suffix_pair"),rbind(date,pair))

  # The original detectable effect added two t quantiles. Section 28w
  # compares this approximation with exact noncentral-t power.
  detectable <- (qt(.975,pair$n-1L)+qt(.8,pair$n-1L))*pair$sd/sqrt(pair$n)
  summary[[name]] <- data.table(mark=name,n_libraries=nrow(d),n_dates=date$n,sd_within_ctrl=control$sd,
       sd_within_mut=mutant$sd,sd_within_pooled=pooled,resid_sd_after_date_genotype=result$results$resid_sd,
       resid_df=result$results$df,date_mean_diff_log2=date$mean,date_diff_sd=date$sd,date_diff_ci95_lo=date$lo,
       date_diff_ci95_hi=date$hi,date_mean_ratio=date$ratio,date_diff_t_p=date$p,n_suffix_pairs=pair$n,
       pair_mean_diff_log2=pair$mean,pair_diff_sd=pair$sd,pair_ci95_lo=pair$lo,pair_ci95_hi=pair$hi,
       pair_mean_ratio=pair$ratio,pair_t_p=pair$p,mde80_log2_suffix_pairs=detectable,mde80_ratio_suffix_pairs=2^detectable)
}
estimates <- rbindlist(intervals)
test <- rbindlist(lapply(exact,"[[","summary"))
adjusted <- rbindlist(lapply(models,"[[","results"))
print(estimates)
print(test[,.(quantity,weighted_mean,weighted_lo,weighted_hi,signflip_p,signflip_floor)])
print(adjusted[,.(mark,genotype_log2,se,ratio,ratio_lo,ratio_hi,p)])
write_precise(estimates,file.path(out,"contrasts.tsv"))
write_precise(test,file.path(out,"date_intervals.tsv"))
write_precise(adjusted,file.path(out,"genotype_fit_date_adjusted.tsv"))
write_precise(rbindlist(summary),file.path(out,"mark_summary.tsv"))
saveRDS(exact,file.path(out,"signs.rds"))
saveRDS(models,file.path(out,"date_models.rds"))
cat("Saved calendar, pairing and conditional comparisons in",out,"\n")
