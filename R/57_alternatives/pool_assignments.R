# 57_alternatives/pool_assignments.R
# Every estimate uses one adult pair and a control screen from the other
# adult batch. The two early selections share the same measured pair.
source("57_em/oriented_dyads.R")
review_folder <- "57_alternatives/tables"
assignments <- data.frame(pair=rep(pair_labels,each=2),early=rep(1:2,4))
assignments$j <- match(assignments$pair,pair_labels)
assignments$opp <- 1L+(assignments$j+1L)%%4L
assignments$screen <- paste0(assignments$early,3L-as.integer(substr(assignments$pair,2,2)))
rownames(assignments) <- paste0(assignments$pair,"_",assignments$screen)
stopifnot(all(substr(assignments$pair,2,2)!=substr(assignments$screen,2,2)),
          all(substr(assignments$pair,2,2)==substr(pair_labels[assignments$opp],2,2)))

# A matrix has 20 rows (all sites and 19 chromosome omissions).
# Combine each metric on its own scale. The range after omitting one
# physical pair complements the interval based on genomic omissions.
pool_intervals <- function(screens) {
  ids <- paste(screens$pair,screens$screen,sep="_")
  stopifnot(length(ids)==8L,setequal(ids,rownames(assignments)))
  rows <- match(rownames(assignments),ids)
  stopifnot(identical(rows,as.integer(rows)))
  rows
}
paired_intervals <- function(measurements,pairs) {
  stopifnot(length(measurements)==8,all(table(pairs)==2L),setequal(pairs,pair_labels))
  estimates <- lapply(pair_labels,function(pair) {
    idx <- which(pairs==pair)
    a <- measurements[[idx[1]]]
    b <- measurements[[idx[2]]]
    stopifnot(identical(colnames(a),colnames(b)),nrow(a)==20L,nrow(b)==20L,
              all(is.finite(a)),all(is.finite(b)))
    (a+b)/2
  })
  avg <- Reduce("+",estimates)/4
  interval <- genomic_interval(avg)
  values <- do.call(cbind,lapply(estimates,function(x) x[1,]))
  colnames(values) <- pair_labels
  omitted <- (rowSums(values)-values)/3
  stopifnot(max(abs(rowMeans(values)-interval$value))<1e-8)
  data.frame(metric=interval$measure,value=interval$value,chr_lo=interval$lo,chr_hi=interval$hi,
     omit_min=apply(omitted,1,min),omit_max=apply(omitted,1,max),values,row.names=NULL)
}
# The input retains one key, a named matrix and site support per
# assignment. Keep every observed assignment and all internal weights
# outside the averaging step so individual cases remain inspectable.
combine_assignments <- function(keys,values) {
  stopifnot(nrow(keys)==length(values))
  fields <- setdiff(names(keys),c("pair","screen"))
  groups <- split(seq_len(nrow(keys)),do.call(paste,keys[fields]))
  dplyr::bind_rows(lapply(groups,function(ids) {
    ids <- ids[pool_intervals(keys[ids,])]
    summary <- paired_intervals(values[ids],keys$pair[ids])
    data.frame(keys[rep(ids[1],nrow(summary)),fields,drop=FALSE],summary,row.names=NULL)
  }))
}
# Move the favored side into the first column. Then do the same in
# the second library. A negative direction swaps the two cytosines.
oriented_calls <- function(y,i,direction,first,second) {
  stopifnot(length(direction)==length(i),all(abs(direction)==1))
  side <- 1L+as.integer(direction<0)
  cbind(CF=y[cbind(i,first,side)],CU=y[cbind(i,first,3L-side)],
        MF=y[cbind(i,second,side)],MU=y[cbind(i,second,3L-side)])
}
count_windows <- function(panel) match(panel$chrom,autosomes)*1e9+panel$start
site_means <- function(chrom,values) {
  counts <- em_sums(cbind(n=1,values),chrom)
  if (min(counts[,1])<=0) stop("No sites after deletion ",rownames(counts)[which.min(counts[,1])])
  counts[,-1,drop=FALSE]/counts[,1]
}
