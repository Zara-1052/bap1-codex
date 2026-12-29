# 85_region_review/section_85r11_covariance_by_rank.R
# Can the tails cancel an association seen across most of the genome?
# Unit: a 25 kb bin and its contribution to the overall Pearson correlation.
# Inputs: 85r01 pilot grid, 80f ordered regional measurements.
# Outputs: 85_region_review/tables/{metric_sensitivity,quantile_means}.tsv and
#          percentile_bins.tsv.gz
# Working directory: research/R
# Rscript 85_region_review/section_85r11_covariance_by_rank.R

suppressPackageStartupMessages(library(dplyr))
source("85_region_review/proportional_response.R")
x <- review_design(pilot=TRUE)
data.table::setDTthreads(1L)
exposure <- c("all_CAC_diff","emseq_CAC","wgbs_CAC","all_CC_diff","emseq_CC",
              "adult_ub_raw","P13_change","adult_change","cov_change")
response <- c("adult_T","adult_share","F_T","F_share","F_H","F_M")
regions <- list(all=rep(TRUE,nrow(x)),male_baseline=baseline_band(x,"M"))
edges <- c(0,1,seq(5,95,5),99,100)

# 1. A rank trend can coexist with little linear covariance. Compare
# both metrics on identical rows before narrowing the control range.
measures <- list()
for (population in names(regions)) {
  data <- x[regions[[population]], ]
  for (a in exposure) for (b in response) {
    u <- data[[a]]
    y <- data[[b]]
    stopifnot(all(is.finite(u)),all(is.finite(y)))
    measures[[paste(population,a,b)]] <- data.frame(population,x=a,y=b,n=length(u),
                      pearson=cor(u,y),spearman=cor(u,y,method="spearman"))
  }
}
associations <- bind_rows(measures)
print(filter(associations,population=="all",y=="F_share"))
write_precise(associations,file.path(region_tables,"metric_sensitivity.tsv"))

# 2. The check of curvature arose after seeing this discrepancy.
# The mean rank ties remain together. Use open left and closed right
# boundaries. The highest group is >99%, including the final bin.
rank_group <- function(u) {
  percentile <- rank(u,ties.method="average")/length(u)*100
  cut(percentile,edges,right=TRUE,include.lowest=TRUE,labels=FALSE)
}
groups <- x[regional_keys]
for (name in c("emseq_CAC","all_CAC_diff","P13_change")) groups[[name]] <- rank_group(x[[name]])
stopifnot(!anyNA(groups))
print(table(groups$emseq_CAC))
write_precise(groups,file.path(region_tables,"percentile_bins.tsv.gz"))

# 3. Standardize using population SD. A group's contribution is
# the sum of its cross-products divided by the size of the entire
# grid. It is not the correlation within that percentile group.
standard <- function(x) (x-mean(x))/sqrt(mean((x-mean(x))^2))
pilot_product <- standard(x$emseq_CAC)*standard(x$F_share)/nrow(x)
print(c(r=sum(pilot_product),top=sum(pilot_product[groups$emseq_CAC==length(edges)-1L])))
summarize_curve <- function(a,b) {
  u <- x[[a]]
  y <- x[[b]]
  contribution <- standard(u)*standard(y)/length(y)
  stopifnot(abs(sum(contribution)-cor(u,y))<1e-12)
  rows <- split(seq_along(u),groups[[a]])
  bind_rows(lapply(seq_along(rows),function(k) {
    i <- rows[[k]]
    chrom <- x$chr_n[i]
    total <- sum(y[i])
    counts <- tabulate(chrom,nbins=19)
    sums <- rowsum(y[i],chrom)
    by_chr <- numeric(19)
    by_chr[as.integer(rownames(sums))] <- sums[,1]
    omitted <- (total-by_chr)/(length(i)-counts)
    stopifnot(all(is.finite(omitted)))
    half <- qt(.975,18)*sqrt(18*mean((omitted-mean(omitted))^2))
    estimate <- mean(y[i])
    data.frame(exposure=a,outcome=b,low_percent=edges[k],high_percent=edges[k+1L],
               n=length(i),smallest_x=min(u[i]),largest_x=max(u[i]),mean_x=mean(u[i]),
               mean_y=estimate,genome_lo=estimate-half,genome_hi=estimate+half,
               contribution_to_r=sum(contribution[i]))
  }))
}
targets <- c("F_T","F_share","F_H","F_M","F1_share","F2_share","F1_T","F2_T","F_T_ctrl","F_share_ctrl",
             "adult_ub_raw","cov_change","P13_change","adult_change")
curves <- list()
for (a in c("emseq_CAC","all_CAC_diff")) for (b in targets)
  curves[[paste(a,b)]] <- summarize_curve(a,b)
summary <- bind_rows(curves)
print(filter(summary,outcome=="F_share",low_percent %in% c(0,5,50,90,95,99)))
write_precise(summary,file.path(region_tables,"quantile_means.tsv"))
cat(nrow(associations),"metric pairs and",nrow(summary),"groups in",region_tables,"\n")
