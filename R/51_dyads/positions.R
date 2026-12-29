# 51_dyads/positions.R
# Common-site measurements from 01 with adjoining M,H columns in pool
# order. The integer storage unit is 0.001, so divide by ten for points.
source("shared/measurements.R")
autosomes <- paste0("chr",1:19)
pools <- read.delim("51_dyads/tables/pools.tsv")
common_grid <- function(chr) {
  d <- read_sites(chr)
  stopifnot(identical(dimnames(d$milli)[[2]],pools$sample_id),
            identical(dimnames(d$milli)[[3]],c("mc","hmc")))
  values <- d$milli[d$common,,,drop=FALSE]
  i <- as.vector(rbind(1:16,17:32))
  v <- matrix(values,ncol=32)[,i]/10
  colnames(v) <- paste(rep(pools$sample_id,each=2),c("mc","hmc"),sep="_")
  stopifnot(!anyNA(v))
  list(pos=d$pos[d$common],value=v)
}

# One row per occurrence. For two overlapping genes the same dyad
# appears twice. start and end define a zero-based half-open interval.
occurrences <- function(pos,start,end) {
  limits <- site_bounds(pos,start,end)
  region <- rep(seq_along(start),limits$n)
  i <- sequence(limits$n,from=limits$left+1L)
  stopifnot(all(pos[i]>=start[region]),all(pos[i]<end[region]))
  list(region=region,index=i,n=limits$n)
}
site_windows <- function(pos,regions,window) {
  if (window=="body") {
    x <- occurrences(pos,regions$start,regions$end)
    expected <- regions$ncg
  } else {
    center <- regions$center
    if (window=="core") x <- occurrences(pos,center-200L,center+201L)
    if (window=="flank") {
      x <- occurrences(pos,center-2000L,center+2001L)
      keep <- abs(pos[x$index]-center[x$region])>500
      x$index <- x$index[keep]
      x$region <- x$region[keep]
      x$n <- tabulate(x$region,nrow(regions))
    }
    expected <- regions[[paste0("n_",window)]]
  }
  if (!is.null(expected) && any(expected!=x$n)) {
    fail <- which(expected!=x$n)[1]
    stop(regions$id[fail]," ",window," has ",x$n[fail]," instead of ",expected[fail]," sites")
  }
  x
}
zone_names <- function(x) if ("ncg" %in% names(x)) "body" else c("core","flank")

# First dimension of x holds chromosomes in genomic order. The output
# starts with the complete total and then omits one autosome at a time.
omit_sum <- function(x) {
  vector <- is.null(dim(x))
  if (vector) x <- matrix(x,ncol=1)
  stopifnot(nrow(x)==19)
  all <- colSums(x)
  ans <- rbind(all,sweep(-x,2,all,"+"))
  rownames(ans) <- c("all",autosomes)
  if (vector) as.numeric(ans[,1]) else ans
}
genomic_interval <- function(x) {
  stopifnot(length(x)==20)
  omitted <- x[-1]
  width <- qt(.975,18)*sqrt((18/19)*sum((omitted-mean(omitted))^2))
  estimate <- unname(x[1])
  data.frame(value=estimate,lo=estimate-width,hi=estimate+width,omit_min=min(omitted),omit_max=max(omitted))
}
