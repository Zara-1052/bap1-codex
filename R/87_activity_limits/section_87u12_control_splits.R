# 87_activity_limits/section_87u12_control_splits.R
# Does matching on independent controls or changing the normal age reference erase the gap?
# Unit: a fixed pair of weighted tails evaluated in one withheld set of libraries.
# Inputs: 37t2 laboratory splits via 87t06, 37u2 single reference fits and 87t02 counts.
# Outputs: tables/held_controls.tsv, held_samples.tsv and age_reference.tsv.
# Working directory: research/R
# Rscript 87_activity_limits/section_87u12_control_splits.R

suppressPackageStartupMessages(library(dplyr))
source("87_activity_limits/profile_data.R")
source("87_activity_limits/curve_limits.R")
panel <- read_profiles()
x <- panel$sites
m <- panel$libraries
groups <- panel$groups
reference <- "37_nuclear/tables"
repeated <- as.data.frame(readRDS(file.path(reference,"history_repeated_weights.rds")))
balance <- read.delim(file.path(reference,"history_repeated_balance.tsv"))

# 1. Evaluate in the opposite control arm. The two DNA arms h
# and two chromatin arms c overlap across fits. Do not count the
# four combinations as independent samples.
cohorts <- split(m,list(m$age,m$mark),drop=TRUE)
effects <- identities <- list()
for (i in which(groups$key$c>=0)) {
  key <- groups$key[i,]
  weights <- groups$pairs[[i]]
  for (cohort in cohorts) {
    held <- cohort[control_arm(cohort)==1-key$c,]
    control <- held$genotype=="ctrl"
    stopifnot(sum(control)*2==nrow(held),nrow(held)>0)
    identities[[length(identities)+1L]] <- data.frame(key[rep(1,nrow(held)),],
                held[c("sample","age","mark","genotype","date")],arm=control_arm(held),row.names=NULL)
    for (zone in c("center","outer")) {
      n <- fragments(x,held,outer=zone=="outer")
      summary <- measured(n,weights,held)$summary
      means <- log2(crossprod(weights,profile_cpm(x,held,outer=zone=="outer")))
      for (tail in c("high","low")) {
        a <- mean(means[tail,control])
        b <- mean(means[tail,!control])
        summary[[paste0(tail,"_ctrl_logcpm")]] <- a
        summary[[paste0(tail,"_mut_logcpm")]] <- b
        summary[[paste0(tail,"_delta")]] <- b-a
      }
      effects[[length(effects)+1L]] <- data.frame(key,age=held$age[1],mark=held$mark[1],zone,summary)
    }
  }
}
withheld <- bind_rows(effects)
print(filter(withheld,target=="Zhao",model=="study_both",age=="adult") %>%
          select(c,h,mark,zone,ctrl,effect,gap_upper,high_delta,low_delta))

# 2. Now change only the normal reference. Rank with one P7 and
# one P60 library. Ask how much Frank activation imbalance remains
# in the withheld normal pair. Preserve the historical 10-digit
# display of that diagnostic alongside its original precision.
atlas <- x[x$panel=="lineage",]
key <- c("target","model","rank_P7","rank_P60")
choices <- repeated %>% distinct(across(all_of(key))) %>%
           left_join(filter(balance,mark=="held_Frank") %>% select(all_of(key),diff),
                     by=key,relationship="one-to-one")
external <- list()
for (i in seq_len(nrow(choices))) {
  tag <- choices[i,]
  w <- semi_join(repeated,tag,by=key)
  rows <- match(w$source_index,atlas$source_index)
  stopifnot(!anyNA(rows),!anyDuplicated(rows))
  weights <- cbind(high=scale_group(w$weight_high),low=scale_group(w$weight_low))
  for (stage in ages) {
    held <- m[m$age==stage & m$mark=="ac",]
    n <- fragments(atlas[rows,],held)
    external[[length(external)+1L]] <- data.frame(target=tag$target,model=tag$model,age=stage,
       p7=tag$rank_P7,p60=tag$rank_P60,held_Frank=as.numeric(sprintf("%.10g",tag$diff)),
       held_Frank_full=tag$diff,measured(n,weights,held)$summary)
  }
}
history <- bind_rows(external)
print(filter(history,target=="Zhao",model=="all_measured",age=="adult") %>%
           select(p7,p60,held_Frank,ctrl,mut,effect,gap_upper))
write_precise(withheld,file.path(limit_tables,"held_controls.tsv"))
write_precise(bind_rows(identities),file.path(limit_tables,"held_samples.tsv"))
write_precise(history,file.path(limit_tables,"age_reference.tsv"))
cat("Saved",nrow(withheld),"control splits and",nrow(history),"reference comparisons in",limit_tables,"\n")
