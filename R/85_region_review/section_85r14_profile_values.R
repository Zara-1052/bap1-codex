# 85_region_review/section_85r14_profile_values.R
# Are the two female batches similar at either end of the male CAC and P13 PC1 distributions?
# Unit: a group of equally ranked 25 kb bins and one observed female pool comparison.
# Inputs: 85r01 regional measures and 85r11 ranks, correlations and CAC summaries.
# Outputs: 85_region_review/tables/{figure,profile_limits}.tsv
# Working directory: research/R
# Rscript 85_region_review/section_85r14_profile_values.R

suppressPackageStartupMessages(library(dplyr))
source("85_region_review/regional_measurements.R")
x <- review_design(TRUE)
groups <- read.delim(file.path(region_tables,"percentile_bins.tsv.gz"))
curves <- read.delim(file.path(region_tables,"quantile_means.tsv"))
metrics <- read.delim(file.path(region_tables,"metric_sensitivity.tsv"))
edges <- c(0,1,seq(5,95,5),99,100)
exposures <- c("emseq_CAC","P13_change")
responses <- c("F_T","F_share")
stopifnot(all(x[regional_keys]==groups[regional_keys]))

# 1. The highest group in the CAC panel need not match the highest
# group in the PC1 panel. Inspect the same window under both rankings.
print(table(CAC=groups$emseq_CAC==22,PC1=groups$P13_change==22))
i <- which(groups$emseq_CAC==22)[1]
print(x[i,c("chrom","start","emseq_CAC","P13_change","F1_T","F2_T","F1_share","F2_share")])

# 2. Within each group compute the two pool differences separately.
# Omit each chromosome directly, using the same region memberships
# throughout. The half-width measures spatial variation.
figure_rows <- function(exposure,response) {
  k <- sub("^F_","",response)
  signal <- x[[exposure]]
  effect <- x[[response]]
  stats <- metrics[metrics$x==exposure & metrics$y==response & metrics$population=="all", ]
  stopifnot(nrow(stats)==1L,abs(stats$pearson-cor(signal,effect))<1e-10)
  by_group <- split(seq_len(nrow(x)),groups[[exposure]])
  bind_rows(lapply(seq_along(by_group),function(bin) {
    i <- by_group[[bin]]
    batch1 <- mean(x[[paste0("F1_",k)]][i])
    batch2 <- mean(x[[paste0("F2_",k)]][i])
    estimate <- (batch1+batch2)/2
    stopifnot(abs(estimate-mean(effect[i]))<1e-10)
    omitted <- vapply(autosomes,function(chr) mean(effect[i[x$chrom[i]!=chr]]),0)
    half <- qt(.975,18)*sqrt(18*mean((omitted-mean(omitted))^2))
    from <- edges[bin]
    to <- edges[bin+1L]
    if (exposure=="emseq_CAC") {
      old <- curves[curves$exposure==exposure & curves$outcome==response & curves$low_percent==from, ]
      stopifnot(nrow(old)==1L,old$n==length(i),abs(estimate-old$mean_y)<1e-10,
                abs(estimate-half-old$genome_lo)<1e-10,abs(estimate+half-old$genome_hi)<1e-10)
    }
    data.frame(exposure,response,percentile_lo=from,percentile_hi=to,percentile_mid=(from+to)/2,
       bins=length(i),min_x=min(signal[i]),max_x=max(signal[i]),mean_x=mean(signal[i]),
       effect=estimate,low=estimate-half,high=estimate+half,F1=batch1,F2=batch2,
       pearson_r=stats$pearson,spearman_rho=stats$spearman)
  }))
}
preview <- figure_rows("emseq_CAC","F_share")
print(filter(preview,percentile_lo %in% c(0,95,99)))
rows <- list()
for (exposure in exposures) for (response in responses)
  rows[[paste(exposure,response)]] <- figure_rows(exposure,response)
values <- bind_rows(rows)
stopifnot(all(aggregate(bins~exposure+response,values,sum)$bins==nrow(x)))

# 3. Keep a common vertical scale for each response across the two
# predictors. Include the individual batch points even beyond an interval.
limits <- values %>% group_by(response) %>% summarise(a=min(low,high,F1,F2),b=max(low,high,F1,F2),
                    bottom=a-.11*(b-a),top=b+.21*(b-a),.groups="drop")
print(limits)
write_precise(values,file.path(region_tables,"figure.tsv"))
write_precise(limits,file.path(region_tables,"profile_limits.tsv"))
cat(nrow(values),"plotted estimates in",region_tables,"\n")
