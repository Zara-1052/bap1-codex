# 85_region_review/section_85r13_joint_directions.R
# In the highest CAC percentile, do more total CG and less H share occur in the same bins?
# Unit: a 25 kb bin with male pilot EM-seq and female CG observations.
# Inputs: 85r01 joint support and the 85r11 ordering.
# Outputs: 85_region_review/tables/{signs.tsv,sign_membership.tsv.gz}
# Working directory: research/R
# Rscript 85_region_review/section_85r13_joint_directions.R

suppressPackageStartupMessages(library(dplyr))
source("85_region_review/regional_measurements.R")
data.table::setDTthreads(1L)
d <- review_design(TRUE)
membership <- read.delim(file.path(region_tables,"percentile_bins.tsv.gz"))
stopifnot(all(d[regional_keys]==membership[regional_keys]))
groups <- list(average="F",batch1="F1",batch2="F2",both=c("F1","F2"))

# 1. This exploratory test followed the inspection of averages.
# Keep the strict upper percentile rule and its ties. The earlier
# group means could have arisen in different genomic bins.
upper <- rank(d$emseq_CAC,ties.method="average")/nrow(d)>.99
stopifnot(identical(upper,membership$emseq_CAC==max(membership$emseq_CAC)))
site <- d[c(regional_keys,"emseq_CAC","F_T","F_share","F_H","F_M")]
site$top <- upper
print(table(top=upper,T_up=d$F_T>0,share_down=d$F_share<0))

# 2. Compare fractions with the same definition in all other bins.
# Each omission deletes that chromosome from both denominators.
prevalence <- function(ok,keep) {
  chromosome <- d$chr_n
  n <- sum(keep)
  observed <- sum(ok & keep)
  lost <- tabulate(chromosome[keep],nbins=19L)
  excluded <- tabulate(chromosome[keep & ok],nbins=19L)
  list(count=observed,n=n,fraction=observed/n,omit=(observed-excluded)/(n-lost))
}
half_width <- function(v) qt(.975,18)*sqrt(18*mean((v-mean(v))^2))
compare_fractions <- function(ok) {
  top <- prevalence(ok,upper)
  rest <- prevalence(ok,!upper)
  difference <- top$fraction-rest$fraction
  diff_half <- half_width(top$omit-rest$omit)
  stopifnot(all(top$omit>0),all(rest$omit>0))
  ratio <- top$fraction/rest$fraction
  ratio_half <- half_width(log(top$omit/rest$omit))
  data.frame(top_count=top$count,top_n=top$n,top_fraction=top$fraction,
             rest_count=rest$count,rest_n=rest$n,rest_fraction=rest$fraction,
             difference,diff_lo=difference-diff_half,diff_hi=difference+diff_half,
             ratio,ratio_lo=ratio*exp(-ratio_half),ratio_hi=ratio*exp(ratio_half))
}

# 3. Repeat with 5hmCG itself, then within each batch. In 'both'
# require the same direction separately in both female comparisons.
# The signs use point estimates without a significance screen.
reports <- list()
for (second in c("share","H")) for (scope in names(groups)) {
  labels <- groups[[scope]]
  get_measure <- function(k) as.matrix(d[paste0(labels,"_",k)])
  total <- get_measure("T")
  other <- get_measure(second)
  methyl <- get_measure("M")
  criteria <- list(T_up=total>0,second_down=other<0,T_up_second_down=total>0 & other<0,
                   T_down_second_up=total<0 & other>0,M_up_second_down=methyl>0 & other<0)
  for (signs in names(criteria)) {
    ok <- rowSums(criteria[[signs]])==length(labels)
    name <- paste(second,scope,signs,sep="_")
    site[[name]] <- ok
    reports[[name]] <- data.frame(second,scope,signs,compare_fractions(ok))
  }
}
summary <- bind_rows(reports)
print(filter(summary,scope %in% c("average","both"),signs %in% c("T_up_second_down","second_down")))
write_precise(summary,file.path(region_tables,"signs.tsv"))
write_precise(site,file.path(region_tables,"sign_membership.tsv.gz"))
cat(sum(upper),"top bins and",sum(!upper),"comparison bins in",region_tables,"\n")
