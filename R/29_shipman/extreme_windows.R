# 29_shipman/extreme_windows.R
# Stratified comparisons in corresponding cell-line conditions.
# All row positions refer to the complete 29sh02 10 kb grid.
regions <- c("intergenic","no_islands","all")
conditions <- c("QuiKO","QKO","Parental")
selectors <- c("H3K27me3","H3K9me3")
targets <- c("H3K36me3","H3K36me2")
adjustments <- c("unadjusted","gc","adjusted","nearby")
window_rows <- function(grid,region) {
  keep <- switch(region,intergenic=grid$intergenic_far,
    no_islands=grid$intergenic_far & !grid$island,all=rep(TRUE,nrow(grid)))
  stopifnot(length(keep)==nrow(grid))
  which(grid$valid & keep)
}
cell_profiles <- function(study,rows,group) {
  assays <- c(selectors,targets)
  result <- lapply(assays,function(k) {
    columns <- study$samples[condition==group & mark==k][order(rep),gsm]
    stopifnot(length(columns)==if(k %in% targets) 3L else 2L)
    study$cpm[rows,columns,drop=FALSE]
  })
  setNames(result,assays)
}
choice_id <- function(region,condition,selector,rep) paste(region,condition,selector,rep,sep="_")

# Use type-7 linear interpolation from the nearer order statistic.
# The prior strata used integer-numbered qcut groups with repeated
# edges removed. A tie goes to the lower right-closed group.
linear_quantiles <- function(x,p) {
  v <- sort(x,method="radix")
  r <- (length(v)-1L)*p
  j <- floor(r)+1L
  gap <- v[pmin(j+1L,length(v))]-v[j]
  h <- r-floor(r)
  ifelse(h<.5,v[j]+gap*h,v[pmin(j+1L,length(v))]-gap*(1-h))
}
quantile_bins <- function(x,k) {
  p <- (0:k)*(1/k)
  cuts <- unique(linear_quantiles(x,(p*100)/100))
  if (length(cuts)<2L) stop("No strata in this measurement")
  group <- findInterval(x,cuts[-c(1L,length(cuts))],left.open=TRUE)
  list(boundaries=cuts,group=group)
}
covariate_groups <- function(bins,other) {
  gc <- quantile_bins(bins$gc,10L)
  cg <- quantile_bins(bins$n_cpg,5L)
  second <- quantile_bins(other,5L)
  values <- data.table(chrom=bins$chrom,gc_bin=gc$group,cpg_bin=cg$group,genic=bins$genic,
                      other=second$group,local=bins$start%/%2000000L)
  list(rows=values,edges=list(gc=gc$boundaries,cpg=cg$boundaries,other=second$boundaries))
}

# Give both extremes exactly the same total weight within each stratum.
# For h high and l low windows, each high receives l/(h+l) and each
# low receives h/(h+l) before normalization. Single-sided strata get
# zero weight. Include every tied bin at a selection cutoff.
extreme_weights <- function(features,high,low,method) {
  keep <- switch(method,unadjusted=character(),gc=c("chrom","gc_bin","cpg_bin","genic"),
      adjusted=c("chrom","gc_bin","cpg_bin","genic","other"),
      nearby=c("chrom","local","gc_bin","genic"))
  if (any(high & low)) stop("High and low selection overlap")
  if (!length(keep)) {
    group <- rep(0L,nrow(features))
    a <- as.numeric(high)
    b <- as.numeric(low)
  } else {
    group <- data.table::frankv(features,cols=keep,ties.method="dense")-1L
    h <- tabulate(group[high]+1L,nbins=max(group)+1L)[group+1L]
    l <- tabulate(group[low]+1L,nbins=max(group)+1L)[group+1L]
    fraction <- h/pmax(h+l,1L)
    a <- high*(1-fraction)
    b <- low*fraction
  }
  if (min(sum(a),sum(b))<5) stop("Insufficient shared mass in ",method)
  a <- a/sum(a)
  b <- b/sum(b)
  if (length(keep)) stopifnot(max(abs(rowsum(a-b,group,reorder=FALSE)))<1e-7)
  list(high=a,low=b,stratum=group)
}

# From a complete set of regional signals compute assignments for one
# selector. Keep the raw and held-out selector values distinct. Select
# only with the chosen replicate of the primary histone mark.
select_extremes <- function(bins,assign,other) {
  limits <- linear_quantiles(assign,c(.1,.9))
  high <- assign>=limits[2L]
  low <- assign<=limits[1L]
  strata <- covariate_groups(bins,other)
  weights <- setNames(lapply(adjustments,function(m) extreme_weights(strata$rows,high,low,m)),adjustments)
  list(row0=bins$row0,limits=limits,high=high,low=low,edges=strata$edges,features=strata$rows,weights=weights)
}
