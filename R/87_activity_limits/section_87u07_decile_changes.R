# 87_activity_limits/section_87u07_decile_changes.R
# How well does a common power curve describe changes across activity deciles?
# Unit: a decile in a held collection, or a ratio of two deciles in one library.
# Inputs: 87u06 rank groups, library means and sample keys.
# Outputs: tables/deciles.tsv, curve_fits.tsv, rank_contrasts.tsv, common_slope.tsv and rank_library_intervals.tsv.
# Working directory: research/R
# Rscript 87_activity_limits/section_87u07_decile_changes.R

suppressPackageStartupMessages(library(dplyr))
source("87_activity_limits/profile_data.R")
source("87_activity_limits/activity_ranks.R")
sets <- readRDS(file.path(limit_tables,"decile_inputs.rds"))
lab <- read.delim(file.path(history_tables,"libraries.tsv"))
measured <- read.delim(file.path(limit_tables,"decile_libraries.tsv.gz"))

# 1. Take the ratio of genotype means per bin. A bin is eligible only
# if every library has positive mean signal. This can fail after
# subtracting flank density. Center only across usable bins.
bins <- curves <- effects <- list()
for (d in sets) {
  tag <- d$key
  y <- d$measurements
  ctrl <- d$sample$genotype=="ctrl"
  ref <- rowMeans(y[,ctrl,drop=FALSE])
  mut <- rowMeans(y[,!ctrl,drop=FALSE])
  valid <- apply(y,1,min)>0
  fold <- power <- additive <- rep(NA_real_,length(ref))
  fold[valid] <- log2(mut[valid]/ref[valid])
  if (tag$mark=="ac" && sum(valid)>=5L) {
    fit <- fit_profile(ref[valid],mut[valid])
    power[valid] <- fit$power
    additive[valid] <- fit$background
    curves[[length(curves)+1L]] <- data.frame(tag,fit$summary,first_valid=which(valid)[1],
                                             n_valid=sum(valid),n_ctl_hold=sum(ctrl))
  }
  bins[[length(bins)+1L]] <- data.frame(tag[rep(1,nrow(y)),],bin=seq_len(nrow(y)),n=d$n,
         valid,rank_cpm=d$rank_cpm,ctrl_cpm=ref,mut_cpm=mut,log_shift=fold,
         shift_centered=fold-mean(fold,na.rm=TRUE),pred_log_shift_power=power,
         pred_log_shift_background=additive,locations=paste(unique(d$sample$date),collapse="|"),row.names=NULL)

  # 2. The tail comparison instead averages within-library log ratios.
  # Compare the tenth to the first, third and sixth deciles.
  for (lo in c(1,3,6)) {
    entry <- data.frame(tag,lo,hi=10)
    if (min(y[c(lo,10),])<=0) {
      result <- data.frame(entry,status="nonpositive_signal")
    } else {
      delta <- log2(y[10,]/y[lo,])
      result <- data.frame(entry,status="ok",ctrl=mean(delta[ctrl]),mut=mean(delta[!ctrl]),
                         delta=mean(delta[!ctrl])-mean(delta[ctrl]),n_ctl_hold=sum(ctrl))
    }
    effects[[length(effects)+1L]] <- result
  }
}
deciles <- bind_rows(bins)
rank_contrasts <- bind_rows(effects)
print(filter(rank_contrasts,subset=="original",lo==1,panel %in% c("frank","lineage")) %>%
  group_by(panel,age,mark,zone) %>% summarize(mean_effect=mean(delta),min=min(delta),max=max(delta),.groups="drop"))
print(count(deciles,zone,valid))

# 3. For H3K27ac, compare centered fits using both ages, one age,
# and the opposite age. Each date has its own centering constant.
slope <- function(x,y) sum(x*y)/sum(x*x)
compare_age <- function(d) {
  both <- slope(d$x,d$y)
  bind_rows(lapply(ages,function(age) {
    within <- d[d$age==age,]
    other <- d[d$age!=age,]
    p <- slope(within$x,within$y)
    q <- slope(other$x,other$y)
    error <- function(b) rms(within$y-b*within$x)
    data.frame(age,ctrl_span_min=min(within$x),ctrl_span_max=max(within$x),
       slope_both=both,slope=p,slope_opposite=q,rmse_both=error(both),rmse_age=error(p),
       rmse_transfer=error(q),rmse_identity=error(1))
  }))
}
common <- deciles %>% filter(mark=="ac",valid) %>%
   group_by(panel,subset,zone,age,ac_hold) %>%
   mutate(x=center_log(ctrl_cpm),y=center_log(mut_cpm)) %>%
   group_by(panel,subset,zone) %>% group_modify(~compare_age(.x)) %>% ungroup()

# 4. Each acetylation library is tested once. Fit collection
# intercepts to all held libraries together. Keep bin numbers separate
# from interval endpoints, which were both called lo/hi in the first run.
library_fits <- function(rows) {
  wide <- rows %>% select(sample,bin,mean_cpm) %>% tidyr::pivot_wider(names_from=bin,values_from=mean_cpm)
  meta <- lab[match(wide$sample,lab$sample),]
  stopifnot(nrow(wide)==if (meta$age[1]=="P12") 8 else 10,!anyNA(wide))
  bind_rows(lapply(c(1,3,6),function(lo) {
    a <- wide[["10"]]
    b <- wide[[as.character(lo)]]
    if (min(a,b)<=0) return(NULL)
    data.frame(low_bin=lo,high_bin=10,contrast(log2(a/b),meta))
  }))
}
by_library <- measured %>% filter(mark=="ac") %>% group_by(panel,subset,age,zone) %>%
    group_modify(~library_fits(.x)) %>% ungroup()
write_precise(deciles,file.path(limit_tables,"deciles.tsv"))
write_precise(bind_rows(curves),file.path(limit_tables,"curve_fits.tsv"))
write_precise(rank_contrasts,file.path(limit_tables,"rank_contrasts.tsv"))
write_precise(common,file.path(limit_tables,"common_slope.tsv"))
write_precise(by_library,file.path(limit_tables,"rank_library_intervals.tsv"))
cat("Saved",length(curves),"profile fits and",nrow(by_library),"library intervals in",limit_tables,"\n")
