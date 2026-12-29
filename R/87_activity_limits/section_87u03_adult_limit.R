# 87_activity_limits/section_87u03_adult_limit.R
# Can a uniform or nonlinear flattening of control profiles account for the adult gap?
# Unit: one observed log2 ratio and two control-specific limits per acetylation library.
# Inputs: 87t02 counts and 87t06 weights, 87u02 optimization rules.
# Outputs: tables/history.tsv, history_libraries.tsv, history_intervals.tsv, history_check_lp.tsv.
# Working directory: research/R
# Rscript 87_activity_limits/section_87u03_adult_limit.R

suppressPackageStartupMessages(library(dplyr))
source("87_activity_limits/profile_data.R")
source("87_activity_limits/curve_limits.R")
panel <- read_profiles()
x <- panel$sites
m <- panel$libraries
groups <- panel$groups
key <- groups$key

# 1. Inspect one age and comparison before applying the same calculation
# to other groups. Each adult control gets its own *best* curve. Only
# then do mutant measurements enter the comparison.
adult <- filter(m,age=="adult",mark=="ac")
w <- history_pair(groups,"Zhao")
counts <- fragments(x,adult)
observed <- group_ratio(counts,w)
inside <- adult$genotype=="ctrl"
upper <- sapply(which(inside),function(i) limits(counts[,i],w)["upper"])
print(data.frame(sample=adult$sample[inside],observed=observed[inside],upper))
cat("Largest adult control limit",max(upper),"and smallest mutant",min(observed[!inside]),"\n")
compared <- observed
compared[inside] <- upper
print(contrast(compared,adult))

# 2. The first five weight sets do not use study samples. For fits
# using control arm c, test only the opposite arm. Keep both versions
# of the chr8 mask and renormalize both groups after restriction.
cohorts <- tidyr::expand_grid(pair=seq_len(nrow(key)),age=ages)
scenarios <- list(original=rep(TRUE,nrow(x)),extended_mask=outside_extended_cre(x))
summary <- details <- fits <- checks <- list()
for (j in seq_len(nrow(cohorts))) {
  i <- cohorts$pair[j]
  tag <- data.frame(key[i,],age=cohorts$age[j])
  series <- m[m$age==tag$age & m$mark=="ac",]
  if (tag$c>=0) series <- series[control_arm(series)==1-tag$c,]
  n <- fragments(x,series)
  controls <- series$genotype=="ctrl"
  stopifnot(sum(controls)*2==nrow(series))
  for (label in names(scenarios)) {
    meta <- data.frame(tag,subset=label)
    weights <- apply(groups$pairs[[i]]*scenarios[[label]],2,scale_group)
    result <- measured(n,weights,series)
    summary[[length(summary)+1L]] <- data.frame(meta,result$summary)
    details[[length(details)+1L]] <- data.frame(meta[rep(1,nrow(series)),],
           series[c("sample","date","genotype")],observed=result$observed,
           lo_bound=ifelse(controls,result$gap_lower,NA_real_),
           hi_bound=ifelse(controls,result$gap_upper,NA_real_),row.names=NULL)
    if (label!="original" || tag$c>=0) next

    # 3. Fit three separate genotype contrasts. The upper gap is
    # positive if the mean observed mutant exceeds the mean upper
    # limit. A linear program checks each primary control independently.
    for (param in c("observed","gap_lower","gap_upper"))
      fits[[length(fits)+1L]] <- data.frame(meta,parameter=param,contrast(result[[param]],series))
    if (tag$target!="FrankPeaks" && tag$model=="raw") next
    for (k in which(controls)) {
      lp <- linear_bounds(support(n[,k],weights))
      error <- max(abs(lp-c(result$gap_lower[k],result$gap_upper[k])))
      if (error>=2e-6) stop(series$sample[k]," ",tag$target," LP difference ",error)
      checks[[length(checks)+1L]] <- data.frame(meta,sample=series$sample[k],
                       lp_low=lp[1],lp_high=lp[2],max_diff=error,row.names=NULL)
    }
  }
}
history <- bind_rows(summary)
individual <- bind_rows(details)
intervals <- bind_rows(fits)
linear <- bind_rows(checks)
print(filter(intervals,model=="all_measured",parameter=="gap_upper"))
cat("Largest numerical difference from linear program",max(linear$max_diff),"log2 units\n")
write_precise(history,file.path(limit_tables,"history.tsv"))
write_precise(individual,file.path(limit_tables,"history_libraries.tsv"))
write_precise(intervals,file.path(limit_tables,"history_intervals.tsv"))
write_precise(linear,file.path(limit_tables,"history_check_lp.tsv"))
cat(nrow(individual),"individual comparisons stored in",limit_tables,"\n")
