# 24_scale/density_groups.R
# Keep the original within-set BED order when a quantile is tied.
# For comparisons that use qcut on values the lower group includes
# boundary ties. Where it used rank(method="first"), break ties first.
density_decile <- function(x,rank_first=FALSE) {
  value <- if (rank_first) rank(x,ties.method="first") else x
  edges <- quantile(value,seq(0,1,.1),names=FALSE,type=7)
  stopifnot(!anyDuplicated(edges))
  cut(value,edges,include.lowest=TRUE,right=TRUE,labels=FALSE)
}

# The full-width coordinate key was deduplicated in 24g. Join to 24d
# by both BED order and all three coordinates, never by gene name.
region_profile <- function(s,scale,matrices,annotations,libraries) {
  d <- matrices[[s]][[scale]]
  a <- annotations[set==s & !duplicate]
  if (!identical(d[,.(chrom,start,end)],a[,.(chrom,start,end)])) {
    bad <- which(d$chrom!=a$chrom | d$start!=a$start | d$end!=a$end)[1L]
    print(d[bad])
    print(a[bad])
    stop("Region order changed in ",s)
  }
  libs <- libraries$lib
  control <- libraries$genotype=="ctrl"
  values <- as.matrix(d[,..libs])
  means <- data.table(ctrl=rowMeans(values[,control,drop=FALSE]),
                      mut=rowMeans(values[,!control,drop=FALSE]))
  cbind(a,means,as.data.table(values))
}

# Form a mutant/control ratio of sums from the arithmetic *mean* signal
# per row within genotype and date. Regions silent in one genotype still
# contribute here. The pooled tail tables separately require both means.
ratio_of_sums <- function(ctrl,mut) log2(sum(mut)/sum(ctrl))
date_signals <- function(d,date,libraries) {
  choose <- libraries$date==date
  ct <- libraries$lib[choose & libraries$genotype=="ctrl"]
  mu <- libraries$lib[choose & libraries$genotype=="mut"]
  stopifnot(length(ct)>0L,length(ct)==length(mu))
  data.table(ctrl=rowMeans(as.matrix(d[,..ct])),mut=rowMeans(as.matrix(d[,..mu])))
}
date_ratios <- function(d,dates,libraries) {
  vapply(dates,function(date) {
    x <- date_signals(d,date,libraries)
    ratio_of_sums(x$ctrl,x$mut)
  },0)
}
# Give both sets a common decile definition. If a set is absent, the
# original tables leave its size missing except in the overlay check.
paired_density <- function(d) {
  per_set <- d[,.(n=.N,median_lfc=median(log2(mut/ctrl)),
                 ros=ratio_of_sums(ctrl,mut)),by=.(dec,group)]
  result <- dcast(per_set,dec~group,value.var=c("n","median_lfc","ros"))
  result[,median_diff:=median_lfc_me3-median_lfc_quiet]
  result[,ros_diff:=ros_me3-ros_quiet]
  result
}
