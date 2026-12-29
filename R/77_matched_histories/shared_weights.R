# 77_matched_histories/shared_weights.R
# One row for each chromosome and stratum. Within a chemical channel
# or lab pool put history 1 and 2 side by side, first core then flank.
# A gene comparison has just one pair of columns per assay.
source("77_matched_histories/baseline_groups.R")

# Expand a sparse chromosome, group and window table to the full
# grid. A missing row adds neither an observation nor an event.
measurement_grid <- function(data,groups,windows,columns) {
  d <- data[data$group %in% groups & data$window %in% windows, ]
  group <- match(d$group,groups)
  window <- match(d$window,windows)
  j <- match(d$chrom,chromosomes)+19L*(d$stratum+64L*((group-1L)+2L*(window-1L)))
  stopifnot(length(groups)==2L,!anyNA(j),!anyDuplicated(j),all(d$stratum %in% 0:63))
  result <- matrix(0,19L*64L*2L*length(windows),length(columns))
  result[j, ] <- as.matrix(d[columns])
  dim(result) <- c(19L,64L,2L*length(windows)*length(columns))
  result
}
channel_grid <- function(data,groups,windows) {
  list(n=measurement_grid(data,groups,windows,paste0(pc_channels,"_n")),
       C=measurement_grid(data,groups,windows,paste0(pc_channels,"_c")),
       expected=measurement_grid(data,groups,windows,paste0(pc_channels,"_p")))
}
cell_labels <- function(groups,windows,assays) {
  expand.grid(group=groups,window=windows,assay=assays,KEEP.OUT.ATTRS=FALSE,stringsAsFactors=FALSE)
}

# Each of the six assays times two histories times one or two
# windows must be present in a bin. All receive that bin's same
# mass. The optional lab table can exclude a stratum but the
# relative weights are determined by the PC observation counts.
common_weights <- function(n,lab_n=NULL) {
  total <- colSums(n)
  active <- rowSums(total>0)==ncol(total)
  if (!is.null(lab_n)) {
    lab_total <- colSums(lab_n)
    active <- active & rowSums(lab_total>0)==ncol(lab_total)
  }
  if (!any(active)) return(NULL)
  kept <- total[active, ,drop=FALSE]
  mass <- 1/rowSums(1/kept)
  weight <- mass/kept
  effective <- colSums(kept*weight)^2/colSums(kept*weight*weight)
  stopifnot(all(abs(colSums(kept*weight)/sum(mass)-1)<1e-12))
  result <- list(active=active,pc=weight,mass=mass,effective=effective,
                 n=colSums(total),used=colSums(kept))
  if (!is.null(lab_n)) {
    lab_kept <- lab_total[active, ,drop=FALSE]
    result$lab <- mass/lab_kept
    result$lab_n <- colSums(lab_total)
    result$lab_used <- colSums(lab_kept)
    result$approximate <- colSums(lab_kept*result$lab)^2/colSums(lab_kept*result$lab^2)
    stopifnot(all(abs(colSums(lab_kept*result$lab)/sum(mass)-1)<1e-12))
  }
  result
}

# Keep fixed weights for the 2,000 shared chromosome draws. A lab
# pool uses the same four weights as every other pool. The PC
# assay-specific weights differ across the chemical channels.
resample_sums <- function(x,active,weights,draws) {
  observed <- x[,active, ,drop=FALSE]
  stopifnot(dim(observed)[3]%%ncol(weights)==0L)
  repeated <- weights[,rep(seq_len(ncol(weights)),length.out=dim(observed)[3]),drop=FALSE]
  weighted <- sweep(observed,c(2,3),repeated,"*")
  draws %*% apply(weighted,c(1,3),sum)
}
weight_table <- function(fit,groups,windows) {
  assays <- pc_channels
  w <- fit$pc
  if (!is.null(fit$lab)) {
    w <- cbind(w,fit$lab)
    assays <- c(assays,"lab")
  }
  fields <- cell_labels(groups,windows,assays)
  data.frame(stratum=rep(which(fit$active)-1L,ncol(w)),
         fields[rep(seq_len(nrow(fields)),each=nrow(w)), ],w=as.vector(w),row.names=NULL)
}

# Signed TKO minus WT effects from percent observed C. A column
# block is the two gene groups, or both core and flank histories.
history_change <- function(rates,control) {
  n <- ncol(rates)%/%6L
  assay <- function(j) rates[,(j-1L)*n+seq_len(n),drop=FALSE]
  compare <- function(j) {
    wt1 <- assay(j+2L)
    wt2 <- assay(j+4L)
    reference <- switch(control,WT1=wt1,WT2=wt2,mean=(wt1+wt2)/2)
    assay(j)-reference
  }
  m <- compare(1L)
  s <- compare(2L)
  list(m=m,s=s,h=s-m)
}
spatial_difference <- function(x) {
  stopifnot(ncol(x)==4L)
  first <- x[,1]-x[,3]
  second <- x[,2]-x[,4]
  cbind(spatial_late=first,spatial_other=second,difference=first-second)
}
