# 51_dyads/section_51l_match_within_elements.R
# Do the spatial effects persist within the same element? Are high-
# and low-share CpGs different at similar control modification?
# Unit: an element with common support in a control stratum.
# Inputs: paired observations in 51j.
# Outputs: 51_dyads/tables/{within_counts.tsv,within_splits.tsv.gz,
# within_average.tsv,within_example.tsv.gz}. Working directory: research/R
# Rscript 51_dyads/section_51l_match_within_elements.R

suppressPackageStartupMessages(library(dplyr))
source("51_dyads/positions.R")
source("51_dyads/baseline.R")
source("51_dyads/within.R")
source("shared/precision.R")
tables <- "51_dyads/tables"
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
spatial <- c("S10","S5","S1","MH10","MH5","MH2.5")
thresholds <- data.frame(width=c(5,10,5),separation=c(.2,.2,.1))
data.table::setDTthreads(1L)

# 1. The same five-point bin in another peak cannot rescue an empty
# cell here. Give each supported element weight one on either side.
loss <- load_windows("atac_loss")
values <- site_metrics(loss$rates,test_pools[[1]])
sites <- loss$sites
locus <- compact_key(sites$chr,sites$center)
cell <- compact_key(locus,baseline_group(values,"S5"))
comparison <- within_weights(locus,cell,sites$zone)
examined <- data.frame(sites,locus,cell,train_S=values[,"train_S"],matched_weight=comparison$weight)
print(head(examined[examined$matched_weight>0,]))
print(table(comparison$used))
write_precise(examined,file.path(tables,"within_example.tsv.gz"))

# 2. Repeat six spatial comparisons under every control split. The
# full comparator includes all sites in the supported elements only.
within_panel <- function(panel) {
  measurements <- load_windows(panel)
  sites <- measurements$sites
  locus <- compact_key(sites$chr,sites$center)
  stopifnot(max(locus)==round(sum(sites$weight)/2))
  result <- list()
  for (chosen in test_pools) {
    x <- site_metrics(measurements$rates,chosen)
    pair <- paste(chosen,collapse="_")
    for (rule in spatial) {
      cell <- compact_key(locus,baseline_group(x,rule))
      result[[paste(pair,rule)]] <- within_contrast(panel,rule,"spatial",pair,sites$zone,
        locus,cell,sites$zone,x,sites$chr)
    }

    # 3. A separate comparison holds the window fixed. The high arm
    # has the largest H/S ratio in the eligible element and baseline
    # cell. Evaluate its difference from the lowest on separate pools.
    for (zone in 0:1) {
      use <- sites$zone==zone
      id <- compact_key(locus[use])
      test <- c("high_share_core","high_share_flank")[zone+1]
      selected <- x[use,,drop=FALSE]
      for (j in seq_len(nrow(thresholds))) {
        width <- thresholds$width[j]
        gap <- thresholds$separation[j]
        rule <- paste0("bin",width,"_delta",100*gap)
        arms <- share_extremes(id,selected,width,gap)
        result[[paste(pair,test,rule)]] <- within_contrast(panel,rule,test,pair,sites$zone[use],
                    id,arms$cell,arms$arm,selected,sites$chr[use])
      }
    }
  }
  cat(panel,length(result),"support checks\n")
  list(support=bind_rows(lapply(result,"[[","support")),estimates=bind_rows(lapply(result,"[[","outcomes")))
}
groups <- parallel::mclapply(screen_panels,within_panel,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(groups,is.list,TRUE))
if (length(bad)) stop(screen_panels[bad[1]]," ",groups[[bad[1]]])
support <- bind_rows(lapply(groups,"[[","support"))
effects <- bind_rows(lapply(groups,"[[","estimates"))

# 4. Keep the range over assignments separate from the interval from
# chromosome omission. Both condition on the same selected observations.
summary <- effects %>% group_by(panel,test,rule,mode,metric) %>%
   summarise(n_min=min(n),n_max=max(n),n_total=max(available),splits=n(),
             first=mean(first),second=mean(second),gap=mean(value),min_gap=min(value),max_gap=max(value),
             min_lo=min(lo),max_hi=max(hi),.groups="drop")
print(filter(summary,panel=="atac_loss",metric %in% c("M","H","S"),rule %in% c("S5","bin5_delta20")) %>%
      dplyr::select(test,rule,mode,metric,n_min,n_max,gap,min_gap,max_gap))
write_precise(support,file.path(tables,"within_counts.tsv"))
saveRDS(effects,file.path(tables,"within_splits.rds"))
write_precise(effects,file.path(tables,"within_splits.tsv.gz"),10)
write_precise(summary,file.path(tables,"within_average.tsv"),10)
cat("Per-locus matching, supported elements and extreme share tests in",tables,"\n")
