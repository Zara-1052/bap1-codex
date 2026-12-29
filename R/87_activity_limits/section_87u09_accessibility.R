# 87_activity_limits/section_87u09_accessibility.R
# Does the difference persist among elements preferentially open in mature granule cells?
# Unit: an external atlas site, then a library restricted to a subset of such sites.
# Inputs: 37s1 P63 reference accessibility, 37r1 activation scores and 87t02/06 counts and weights.
# Outputs: tables/specificity.tsv, specificity_balance.tsv, quintiles.tsv and specificity_members.rds.
# Working directory: research/R
# Rscript 87_activity_limits/section_87u09_accessibility.R

suppressPackageStartupMessages(library(dplyr))
source("87_activity_limits/profile_data.R")
source("87_activity_limits/curve_limits.R")
source("87_activity_limits/site_order.R")
source("87_activity_limits/activity_ranks.R")
panel <- read_profiles()
atlas <- panel$sites$panel=="lineage"
x <- panel$sites[atlas,]
m <- panel$libraries
normal <- "37_nuclear/tables"
access <- read.delim(file.path(normal,"history_access_controls_10g.tsv.gz"))
scores <- read.delim(file.path(normal,"normal_lineage_scores_10g.tsv.gz"))
order_sites <- function(data) {
  k <- match(x$source_index,data$source_index)
  stopifnot(!anyNA(k),!anyDuplicated(data$source_index),
            all(data$center[k]==x$center),all(data$chrom[k]==x$chrom))
  data[k,]
}
access <- order_sites(access)
scores <- order_sites(scores)

# 1. Require the accessibility preference separately in both sexes.
# One CPM is added to numerator and denominator. A stricter ratio
# describes the reference, without directly observing Bap1 cell types.
female <- (access$P63_F_mature+1)/(access$P63_F_other+1)
male <- (access$P63_M_mature+1)/(access$P63_M_other+1)
lower <- pmin(female,male)
upper <- pmax(female,male)
choices <- list(all=rep(TRUE,nrow(x)),GC_both=lower>1,GC2_both=lower>2,
       GC3_both=lower>3,GC4_both=lower>4,other_both=upper<1,inconsistent=lower<=1 & upper>=1)
print(vapply(choices,sum,0))
features <- c("P63_mature","P63_other","P14_mature","P14_diff","P07_other",
              "P07_mature","P07_prog","P07_diff","P14_other","Frank","Zhao","d4","d8","d14")
balance <- summaries <- bins <- fifths <- list()
for (target in c("Frank","Zhao")) {
  base <- history_pair(panel$groups,target)[atlas,]
  for (label in names(choices)) {
    keep <- choices[[label]]
    w <- apply(base*keep,2,scale_group)
    meta <- data.frame(target,subset=label,eligible=sum(keep))

    # 2. Restriction changes the population and the covariate balance.
    # Standardize by the population SD in the full active atlas.
    for (f in features) {
      value <- if (f %in% names(access)) access[[f]] else scores[[f]]
      group_means <- colSums(w*value)
      difference <- sum((w[,1]-w[,2])*value)
      spread <- sqrt(mean((value-mean(value))^2))
      balance[[length(balance)+1L]] <- data.frame(meta,feature=f,high=group_means[1],low=group_means[2],
                                             diff=difference,smd=difference/spread,row.names=NULL)
    }
    effective <- 1/colSums(w^2)
    if (min(effective)<100) {
      summaries[[length(summaries)+1L]] <- data.frame(meta,eff_high=effective[1],
                   eff_low=effective[2],status="too little support")
      next
    }
    for (stage in ages) for (assay in c("ac","ub")) {
      cohort <- m[m$age==stage & m$mark==assay,]
      for (zone in c("center","flanks")) {
        y <- fragments(x,cohort,zone=="flanks")
        effect <- evaluate_sites(y,w,cohort)
        summaries[[length(summaries)+1L]] <- data.frame(meta,age=stage,mark=assay,zone,status="ok",effect)
      }
    }
  }

  # 3. Return to the unfiltered panel and rank its sites in controls
  # from all *other* acquisition dates. Five bins give support for
  # reweighting both tails even in the lowest activity group.
  for (stage in ages) {
    ac <- m[m$age==stage & m$mark=="ac",]
    for (date in sort(unique(ac$date))) {
      rankers <- ac[ac$date!=date & ac$genotype=="ctrl",]
      held <- ac[ac$date==date,]
      signal <- mean_in_order(profile_cpm(x,rankers))
      group <- rank_bins(signal,5L)
      fifths[[paste(target,stage,date,sep="_")]] <- group
      n <- fragments(x,held)
      for (rank in seq_len(5L)) {
        w <- apply(base*(group==rank),2,scale_group)
        meta <- data.frame(target,age=stage,date,rank,mean_rank_cpm=mean(signal[group==rank]))
        effective <- 1/colSums(w^2)
        if (min(effective)<100) {
          row <- data.frame(meta,eff_high=effective[1],eff_low=effective[2],status="too little support")
        } else {
          means <- rowMeans(crossprod(w,n[,held$genotype=="ctrl",drop=FALSE]))
          row <- data.frame(meta,status="ok",evaluate_sites(n,w,held,rank=FALSE),
                            high_count_ctrl=means[1],low_count_ctrl=means[2],row.names=NULL)
        }
        bins[[length(bins)+1L]] <- row
      }
    }
  }
}
subsets <- bind_rows(summaries)
quintiles <- bind_rows(bins)
print(filter(subsets,target=="Zhao",age=="adult",zone=="center",mark=="ac") %>%
       select(subset,n_high,n_low,effect,gap_upper,prob_ctrl,prob_mut))
print(filter(quintiles,target=="Zhao",age=="adult") %>% group_by(rank) %>%
       summarize(minimum=min(effect),average=mean(effect),maximum=max(effect)))
saveRDS(list(key=x[,1:5],female=female,male=male,choices=choices,fifths=fifths),
        file.path(limit_tables,"specificity_members.rds"))
write_precise(subsets,file.path(limit_tables,"specificity.tsv"))
write_precise(bind_rows(balance),file.path(limit_tables,"specificity_balance.tsv"))
write_precise(quintiles,file.path(limit_tables,"quintiles.tsv"))
cat("Saved",nrow(subsets),"reference restrictions and",nrow(quintiles),"fifths in",limit_tables,"\n")
