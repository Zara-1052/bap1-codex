# 29_contacts/zic_windows.R
# Each chromosome band stores counts by smaller endpoint and lag.
# Read a single pixel before averaging, allowing for distinct
# expectations at every separation.
source("29_contacts/contact_grid.R")
pixel_measurements <- function(a,b,valid,band,w,base) {
  left <- pmin(a,b)
  right <- pmax(a,b)
  lag <- right-left
  stopifnot(min(left)>=0L,max(right)<nrow(band),max(lag)<ncol(band))
  count <- band[cbind(left+1L,lag+1L)]
  expected <- base[lag+1L]
  signal <- count*w[left+1L]*w[right+1L]
  oe <- signal/expected
  count[!valid] <- NA_integer_
  oe[!valid] <- NA_real_
  data.table(left,right,lag,count,expected,oe)
}
# For each observed pixel take the mean of its own eligible controls.
# Six shifts correspond to ±25, ±50 and ±75 kb. Then average over the
# same focal cells for the observed and both control values.
local_contacts <- function(focal,moved,band,w,base) {
  n <- length(shifts)
  observed <- pixel_measurements(focal$bin1,focal$bin2,focal$use,band,w,base)
  shifted <- pixel_measurements(moved$bin1+moved$offset,moved$other,moved$same,band,w,base)
  fixed <- pixel_measurements(moved$bin1,moved$other,moved$fixed,band,w,base)
  observed[,same_mean:=rowMeans(matrix(shifted$oe,ncol=n,byrow=TRUE),na.rm=TRUE)]
  observed[,fixed_mean:=rowMeans(matrix(fixed$oe,ncol=n,byrow=TRUE),na.rm=TRUE)]
  cells <- cbind(focal,observed)
  if (any(!is.finite(cells[use==TRUE,same_mean+fixed_mean+oe]))) {
    print(cells[use==TRUE & !is.finite(same_mean+fixed_mean+oe)][1])
    stop("An eligible contact or its background is missing")
  }
  scores <- cells[,.(npix=.N,nvalid=sum(use),n_raw=sum(count[use]),
                     oe=mean(oe[use]),bg_oe=mean(same_mean[use]),fixed_oe=mean(fixed_mean[use])),
                   by=.(analysis,anchor,partner,flank)]
  # Zero counts are valid on the observed scale. A zero numerator
  # or denominator makes a log ratio unavailable.
  scores[,log_oe:=ifelse(oe>0,log2(oe),NA_real_)]
  scores[,log_preference:=ifelse(oe>0 & bg_oe>0,log2(oe/bg_oe),NA_real_)]
  scores[,log_fixed_bait:=ifelse(oe>0 & fixed_oe>0,log2(oe/fixed_oe),NA_real_)]
  list(cells=cells,scores=scores)
}
# A profile position needs all focal viewpoints and a minimum 20 kb
# separation from each one. Report their sum of counts and mean O/E.
contact_track <- function(anchors,targets,valid,band,w,base) {
  n <- length(anchors)
  a <- rep(anchors,length(targets))
  b <- rep(targets,each=n)
  eligible <- valid[a+1L] & valid[b+1L] & abs(a-b)>=4L
  values <- pixel_measurements(a,b,eligible,band,w,base)
  data.table(start=targets*map_res,n=colSums(matrix(values$count,nrow=n)),
             oe=colMeans(matrix(values$oe,nrow=n)))
}
