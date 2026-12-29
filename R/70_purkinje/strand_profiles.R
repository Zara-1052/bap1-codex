# 70_purkinje/strand_profiles.R
# A dyad can have two different values at the same stage. The raw
# orientation follows the reference: C is plus and G is minus.
source("shared/measurements.R")
pc_stages <- c("p0","p7","wt","tk")
pc_tracks <- c("p0","p7","adult","tko")
pc_marks <- c("m","h")
pc_grid <- function(chr) readRDS(file.path("70_purkinje/grid",paste0(chr,".rds")))

# Use a double-precision running total in genomic order for the
# historical independent range-sum calculation. A query covers
# all positions starting at its BED start and before its end.
region_totals <- function(pos,values,start,end) {
  index <- site_bounds(pos,start,end)
  sums <- vapply(seq_len(ncol(values)),function(j) {
    # Recursive filter y[i] = x[i] + y[i-1] retains the exact
    # order of additions even on platforms with extended precision.
    cumulative <- c(0,as.numeric(stats::filter(values[,j],filter=1,method="recursive")))
    cumulative[index$right+1L]-cumulative[index$left+1L]
  },numeric(length(start)))
  colnames(sums) <- colnames(values)
  list(n=index$n,sums=sums)
}
# The older calculation averages the *whole gene*, including all
# unobserved bases. Keep the floored and continuous choices together.
historical_body <- function(genes,pos,values) {
  found <- region_totals(pos,values,genes$start-1L,genes$end)
  width <- genes$end-genes$start+1L
  amount <- rowSums(found$sums)
  ratio <- found$sums[,"h"]/amount
  ratio[amount<=0] <- NA_real_
  data.frame(covered=found$n,m=found$sums[,"m"]/width,h=found$sums[,"h"]/width,
    ratio=ifelse(amount/width>=.01,ratio,0),unfloored=ratio)
}
