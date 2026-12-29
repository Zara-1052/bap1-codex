# 45_acquisition/window_signal.R
# The central 500 bp occupies two bins. Add one bin on each side for
# the 1 kb window. Subtract that window from 4 kb to form the two flanks.
window_counts <- function(grid, start, filters) {
  index <- start %/% 250L
  stopifnot(all(start %% 500L==0), min(index)>=7L,max(index)+9L<=nrow(grid))
  counts <- array(0L,dim=c(length(start),3L,length(filters)),
                  dimnames=list(NULL,c("central","near","flank"),filters))
  for (method in filters) {
    total <- c(0L,cumsum(grid[,method]))
    center <- total[index+3L] - total[index+1L]
    near <- total[index+4L] - total[index]
    flank <- total[index+10L] - total[index-6L] - near
    stopifnot(min(flank)>=0L,all(center<=near))
    counts[,,method] <- cbind(center,near,flank)
  }
  for (j in c(1L,length(index),which.max(counts[,"near",1]))) {
    i <- index[j]
    direct <- function(offsets) colSums(grid[i+offsets,filters,drop=FALSE])
    stopifnot(all(counts[j,"central",]==direct(1:2)),
              all(counts[j,"near",]==direct(0:3)),
              all(counts[j,"flank",]==direct(c(-6:-1,4:9))))
  }
  counts
}
# Contrast of pooled-condition means on a depth-normalized scale. The
# minimum mutant minus maximum control determines strict separation.
# Sum across columns in input order. Extended precision in rowMeans
# changes rounding of the mean-log alternative at a near-zero difference.
sample_average <- function(v) Reduce("+",as.list(as.data.frame(v))) / ncol(v)
signal_change <- function(x,mutant) {
  ctrl <- x[,!mutant,drop=FALSE]
  mut <- x[,mutant,drop=FALSE]
  a <- sample_average(ctrl)
  b <- sample_average(mut)
  gap <- do.call(pmin,unname(as.list(as.data.frame(mut)))) -
         do.call(pmax,unname(as.list(as.data.frame(ctrl))))
  list(control=log2(a+.25),delta=log2((b+.25)/(a+.25)),strict=gap>0)
}

# Include all measured libraries in raw counts. Restrict to the balanced
# set for primary estimates and for the two scaling alternatives.
mark_summary <- function(raw,meta) {
  use <- meta$included
  mutant <- meta$gt[use]=="mut"
  batches <- meta$collection[use]
  stopifnot(2*sum(mutant)==length(mutant))
  mark <- unique(meta$mark)
  result <- list()
  for (method in dimnames(raw)[[3]]) {
    y <- matrix(raw[,"near",method,use,drop=FALSE],nrow=dim(raw)[1])
    multiplier <- 1e6 / meta[[method]][use]
    cpm <- sweep(y,2L,multiplier,"*")
    near <- signal_change(cpm,mutant)
    if (method!="unique") {
      result[[method]] <- near$delta
      next
    }
    # A common 1 kb unit makes the .25 CPM offset comparable between widths.
    central <- signal_change(2*sweep(raw[,"central",method,use],2L,multiplier,"*"),mutant)
    flank <- signal_change(sweep(raw[,"flank",method,use],2L,multiplier,"*") * (1/3),mutant)
    result$c <- near$control
    result$d <- near$delta
    result$pool <- as.integer(rowSums(y))
    result$strict <- near$strict
    result$dc <- central$delta
    result$df <- flank$delta
    result$flank_c <- flank$control
    result$mean_log <- sample_average(log2(cpm[,mutant,drop=FALSE]+.25)) -
                       sample_average(log2(cpm[,!mutant,drop=FALSE]+.25))
    for (scale in c("TMM","TMMwsp"))
      result[[scale]] <- signal_change(sweep(cpm,2L,meta[[scale]][use],"/"),mutant)$delta
    if (mark=="k4") {
      all <- sweep(raw[,"near",method, ],2L,1e6/meta[[method]],"*")
      result$extra <- signal_change(all,meta$gt=="mut")$delta
    }
    for (j in seq_along(unique(batches))) {
      selected <- batches==sort(unique(batches))[j]
      stopifnot(2*sum(mutant[selected])==sum(selected))
      within <- signal_change(cpm[,selected,drop=FALSE],mutant[selected])
      result[[paste0("d",j-1L)]] <- within$delta
      result[[paste0("c",j-1L)]] <- within$control
      result[[paste0("all",j-1L)]] <- within$strict
    }
  }
  names(result) <- paste0(mark,"_",names(result))
  as.data.frame(lapply(result,function(x) if (is.double(x)) float32(x) else x))
}
