# 87_activity_limits/section_87u04_pool_or_omit.R
# Does combining libraries or dropping chromosomes move the flattening limit?
# Unit: one within-age pooled profile, or a fixed set of libraries minus one autosome.
# Inputs: 87t02 counts, 87t06 overlap weights, 87u03 full estimates.
# Outputs: tables/history_pooled.tsv, history_omit.tsv and history_genomic.tsv.
# Working directory: research/R
# Rscript 87_activity_limits/section_87u04_pool_or_omit.R

suppressPackageStartupMessages(library(dplyr))
source("87_activity_limits/profile_data.R")
source("87_activity_limits/curve_limits.R")
source("87_activity_history/resample_history.R")
panel <- read_profiles()
x <- panel$sites
m <- panel$libraries
groups <- panel$groups
original <- read.delim(file.path(limit_tables,"history.tsv")) %>% filter(subset=="original")

# 1. Compare averaging profiles after depth adjustment with pooling
# every fragment. Only within-profile ratios enter the fit, so the
# common factor of one million can be omitted.
pooled <- function(n,series,w,tag) {
  strata <- c("all",sort(unique(series$date)))
  results <- list()
  for (date in strata) {
    take <- date=="all" | series$date==date
    control <- series$genotype[take]=="ctrl"
    raw <- n[,take,drop=FALSE]
    equal <- sweep(raw,2,series$total[take],"/")
    for (name in c("equal_library","pooled_read")) {
      counts <- if (name=="equal_library") equal else raw
      ctrl <- rowMeans(counts[,control,drop=FALSE])
      mut <- rowMeans(counts[,!control,drop=FALSE])
      predicted <- limits(ctrl,w)
      observed <- group_ratio(mut,w)
      results[[length(results)+1L]] <- data.frame(tag,date,denominator=name,
           ctrl=group_ratio(ctrl,w),mut=observed,lo_bound=predicted[1],hi_bound=predicted[2],
           gap_lower=observed-predicted[1],gap_upper=observed-predicted[2],row.names=NULL)
    }
  }
  bind_rows(results)
}

# 2. Recalculate the optimum for each chromosome deletion. The
# matched weights are held fixed except for normalization after
# removing sites. Chromosomes are not biological replicates.
pool <- jack <- list()
for (i in seq_len(nrow(groups$key))) for (age in ages) {
  tag <- data.frame(groups$key[i,],age,subset="original")
  series <- m[m$age==age & m$mark=="ac",]
  if (tag$c>=0) series <- series[control_arm(series)==1-tag$c,]
  n <- fragments(x,series)
  w <- apply(groups$pairs[[i]],2,scale_group)
  pool[[length(pool)+1L]] <- pooled(n,series,w,tag)
  if (tag$c>=0 || (tag$target!="FrankPeaks" && tag$model=="raw")) next
  for (chrom in unique(x$chrom)) {
    reduced <- apply(w*(x$chrom!=chrom),2,scale_group)
    fit <- measured(n,reduced,series)
    jack[[length(jack)+1L]] <- data.frame(tag,fit$summary,dropped=chrom)
  }
}
omitted <- bind_rows(jack)
averages <- bind_rows(pool)
print(filter(averages,target=="Zhao",model=="all_measured",date=="all"))

# 3. Summarize deletion spread around the full estimate using t(18).
outcomes <- c("effect","gap_upper","gap_lower")
long <- omitted %>% tidyr::pivot_longer(all_of(outcomes),names_to="parameter")
point <- original %>% tidyr::pivot_longer(all_of(outcomes),names_to="parameter",values_to="delta") %>%
  select(target,model,age,parameter,delta)
genomic <- long %>% group_by(target,model,age,parameter) %>%
  summarize(n=n(),se=jackknife_se(value),min_dropped=min(value),max_dropped=max(value),.groups="drop") %>%
  left_join(point,by=c("target","model","age","parameter"),relationship="one-to-one") %>%
  mutate(lo=delta-qt(.975,n-1)*se,hi=delta+qt(.975,n-1)*se)
stopifnot(all(genomic$n==19),!anyNA(genomic))
genomic <- select(genomic,target,age,parameter,delta,se,lo,hi,min_dropped,max_dropped)
print(filter(genomic,parameter=="gap_upper"))
write_precise(averages,file.path(limit_tables,"history_pooled.tsv"))
write_precise(omitted,file.path(limit_tables,"history_omit.tsv"))
write_precise(genomic,file.path(limit_tables,"history_genomic.tsv"))
cat("Saved",nrow(averages),"pools and",nrow(omitted),"genomic omissions in",limit_tables,"\n")
