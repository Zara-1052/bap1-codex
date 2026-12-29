# 87_activity_limits/section_87u08_transfer.R
# Do response curves learned elsewhere predict the changes at the test sites?
# Unit: a normal site in a training decile, then a target ratio in a held collection.
# Inputs: 87t02 fragment counts and 87t06 fixed external group weights.
# Outputs: tables/training.tsv, training_sets.rds, objective.tsv, transfer.tsv and transfer_summary.tsv.
# Working directory: research/R
# Rscript 87_activity_limits/section_87u08_transfer.R

suppressPackageStartupMessages(library(dplyr))
source("87_activity_limits/profile_data.R")
source("87_activity_limits/activity_ranks.R")
source("87_activity_limits/transfer_fit.R")
panel <- read_profiles()
x <- panel$sites
ac <- filter(panel$libraries,mark=="ac")
w <- panel$groups
targets <- list(FrankPeaks=history_pair(w,"FrankPeaks","raw"),
                Frank=history_pair(w,"Frank"),Zhao=history_pair(w,"Zhao"))
test <- Reduce("|",lapply(targets,function(weights) rowSums(weights)>0))
clearances <- c(2000L,100000L)

# 1. Each training date has control and mutant observations. Rank
# training sites by other dates' normal CPM at the same age. Training
# and testing differ by genomic location but share the animals.
make_cases <- function(train) {
  cases <- list()
  for (stage in ages) {
    series <- ac[ac$age==stage,]
    for (date in unique(series$date)) {
      ranking <- series[series$date!=date & series$genotype=="ctrl",]
      group <- rank_bins(mean_in_order(profile_cpm(x[train,],ranking)))
      held <- series[series$date==date,]
      scaled <- profile_cpm(x,held)
      ctrl <- scaled[,held$genotype=="ctrl",drop=FALSE]
      mut <- scaled[,held$genotype=="mut",drop=FALSE]
      outcome <- mean_in_order(mut[train,,drop=FALSE])
      training <- ctrl[train,,drop=FALSE]
      cases[[date]] <- list(age=stage,date=date,bin=group,scale=mean(training),
           control=training,observed=center_log(as.vector(bin_means(matrix(outcome,ncol=1),group))),
           control_all=ctrl,outcome_all=mut)
    }
  }
  cases
}

# 2. Fit the common curve once. Also allow a separate curve for
# each age or each collection, and transfer the opposite age's fit
# as a stricter test. Check the selected minimum against both ends.
membership <- objectives <- training <- comparisons <- list()
for (margin in clearances) {
  train <- distant_sites(x,test,margin)
  cases <- make_cases(train)
  stopifnot(sum(train)>5000)
  cat(sum(train),"training sites with clearance",margin,"bp\n")
  membership[[as.character(margin)]] <- list(rows=which(train),groups=lapply(cases,"[[","bin"),
                            scale=vapply(cases,"[[",0,"scale"),age=vapply(cases,"[[","","age"))
  case_age <- vapply(cases,"[[","","age")
  groups <- c(list(common=cases),split(cases,case_age),lapply(cases,list))
  for (kind in c("power","constant_floor")) {
    fit <- lapply(groups,fit_transform,kind=kind)
    objectives[[length(objectives)+1L]] <- bind_rows(lapply(fit,"[[","trials"),.id="training_set") %>%
          mutate(curve=kind,clearance=margin)
    for (d in cases) {
      other <- setdiff(ages,d$age)
      levels <- c(common="common",age=d$age,date=d$date,other_age=other)
      for (level in names(levels)) {
        p <- fit[[levels[[level]]]]$parameter
        tag <- data.frame(age=d$age,date=d$date,n_train=sum(train),clearance=margin,
                 n_lib=ncol(d$outcome_all),fit=level,curve=kind,parameter=p,
                 train_rmse=rms(bin_residual(d,p,kind)))
        training[[length(training)+1L]] <- tag

        # 3. Apply the transformation site by site, then average
        # each group. A positive residual means mutants have a larger
        # high-to-low log ratio than this curve predicts.
        pred <- transform_sites(d$control_all/d$scale,p,kind)
        for (target in names(targets)) {
          weights <- targets[[target]]
          ref <- mean(group_ratio(d$control_all,weights))
          obs <- mean(group_ratio(d$outcome_all,weights))
          model <- mean(group_ratio(pred,weights))
          comparisons[[length(comparisons)+1L]] <- data.frame(tag,target,ctrl=ref,mut=obs,pred=model,
                             pred_delta=model-ref,delta=obs-ref,residual=obs-model)
        }
      }
    }
  }
}

# 4. The fit weights dates equally, but the final contrast weights
# by mutant library count. Keep each date's residual range.
transfer <- bind_rows(comparisons)
summary <- transfer %>% group_by(age,target,curve,clearance,fit) %>%
   summarize(min_date=min(residual),max_date=max(residual),
             across(c(ctrl,mut,pred,pred_delta,delta,residual),~weighted.mean(.x,n_lib)),.groups="drop")
print(filter(summary,curve=="power",clearance==2000,fit=="common"))
saveRDS(membership,file.path(limit_tables,"training_sets.rds"))
write_precise(bind_rows(objectives),file.path(limit_tables,"objective.tsv"))
write_precise(bind_rows(training),file.path(limit_tables,"training.tsv"))
write_precise(transfer,file.path(limit_tables,"transfer.tsv"))
write_precise(summary,file.path(limit_tables,"transfer_summary.tsv"))
cat(nrow(transfer),"target comparisons written in",limit_tables,"\n")
