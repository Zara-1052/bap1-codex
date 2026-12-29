# 65_gst_scale/histograms.R
# For type-7 interpolation in the complete distribution, the position
# at probability p is 1 + (N-1)*p. Count tied heights without expanding
# them back into millions of identical observations.
height_quantile <- function(value,n,p) {
  i <- order(value,method="radix")
  cumulative <- cumsum(n[i])
  location <- 1+(sum(n)-1)*p
  lower <- floor(location)
  upper <- ceiling(location)
  a <- value[i[findInterval(lower-1,cumulative)+1L]]
  b <- value[i[findInterval(upper-1,cumulative)+1L]]
  a+(location-lower)*(b-a)
}
frequencies <- function(x) {
  values <- unique(x)
  data.frame(value=values,n=tabulate(match(x,values),nbins=length(values)))
}
# A chromosome's height dictionary has a stable code for every bin.
# Count selected entries with tabulate(), including zeros.
kept_heights <- function(grid,codes,keep) {
  n <- tabulate(codes[keep],nbins=length(grid$book))
  use <- n>0
  data.frame(value=grid$book[use],n=n[use])
}
log2_group_ratio <- function(x,genotype) log2(mean(x[genotype=="mut"])/mean(x[genotype=="ctrl"]))
