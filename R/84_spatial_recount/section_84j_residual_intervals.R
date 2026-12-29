# 84_spatial_recount/section_84j_residual_intervals.R
# Do the four measured pools agree on the remaining DNA difference?
# Unit: a position-specific matched group difference in percentage points.
# Inputs: 84i per-pair outcomes under direct deletion of each autosome.
# Outputs: 84_spatial_recount/tables/{residual_intervals.tsv,residual_profiles.tsv.gz}
# Working directory: research/R
# Rscript 84_spatial_recount/section_84j_residual_intervals.R

suppressPackageStartupMessages(library(dplyr))
source("84_spatial_recount/paired_effects.R")
profiles <- readRDS(file.path(audit_tables,"residual_omissions.rds"))
means <- read.delim(file.path(audit_tables,"residual_means.tsv"))

# 1. Average across the 24 rotations within each held DNA pair.
# Fold 1 holds the first pair out. Order the two female and two
# male comparisons by the evaluated pool, not the calibration label.
key <- c("contrast","step","zone","omit")
held <- profiles %>% group_by(contrast,step,zone,omit,fold) %>%
    summarise(n=n(),across(c(F,M,CAC),mean),.groups="drop")
stopifnot(all(held$n==24L))
first <- filter(held,fold==1L) %>% select(all_of(key),F1=F,M1=M,CAC_1=CAC)
second <- filter(held,fold==0L) %>% select(all_of(key),F2=F,M2=M,CAC_2=CAC)
by_pool <- inner_join(first,second,by=key,relationship="one-to-one") %>%
    mutate(CAC=(CAC_1+CAC_2)/2) %>% select(all_of(key),all_of(measured_pairs),CAC)
stopifnot(nrow(by_pool)==nrow(first),nrow(first)==nrow(second))
print(filter(by_pool,omit==0L,zone=="mid"))

# 2. A difference between bands uses the same chromosome deletion in
# both. Preserve the covariance before calculating the jackknife.
core_minus <- function(band) {
  x <- filter(by_pool,zone=="core") %>% arrange(contrast,step,omit)
  y <- filter(by_pool,zone==band) %>% arrange(contrast,step,omit)
  stopifnot(identical(x[c("contrast","step","omit")],y[c("contrast","step","omit")]))
  fields <- c(measured_pairs,"CAC")
  x[fields] <- x[fields]-y[fields]
  x$zone <- paste0("core_minus_",band)
  x
}
all_zones <- bind_rows(by_pool,core_minus("outer"),core_minus("mid"))
write_precise(all_zones,file.path(audit_tables,"residual_profiles.tsv.gz"))

# 3. Use 18 df for the 19 deletions and 3 df for the four measured
# pair differences. The CAC track average has no second interval.
intervals <- function(d) {
  stopifnot(identical(d$omit,0:19))
  per_pool <- as.matrix(d[measured_pairs])
  observations <- per_pool[1, ]
  half <- qt(.975,3)*sd(observations)/2
  estimate <- c(mean(observations),d$CAC[1])
  leave_out <- cbind(rowMeans(per_pool),d$CAC)[-1, ]
  spread <- apply(leave_out,2,sd)*18/sqrt(19)*qt(.975,18)
  data.frame(d[rep(1,2),c("contrast","step","zone")],metric=c("adult","CAC"),
     estimate,genome_lo=estimate-spread,genome_hi=estimate+spread,
     pool_lo=c(estimate[1]-half,NA),pool_hi=c(estimate[1]+half,NA),
     rbind(observations,rep(NA_real_,4)),row.names=NULL)
}
ix <- interaction(all_zones[c("contrast","step","zone")],drop=TRUE)
results <- bind_rows(lapply(split(all_zones,ix),intervals))
for (zone in central_bands) for (metric in c("adult","CAC")) {
  d <- results[results$zone==zone & results$metric==metric, ]
  expected <- means[[paste(zone,metric,sep="_")]]
  j <- match(paste(d$contrast,d$step),paste(means$contrast,means$step))
  stopifnot(max(abs(d$estimate-expected[j]))<1e-10)
}
print(filter(results,step=="cal_Ac_ATAC_K36",zone %in% c("mid","core_minus_mid")))
write_precise(results,file.path(audit_tables,"residual_intervals.tsv"))
cat(nrow(results),"interval rows saved in",audit_tables,"\n")
