# 29_coding/fragment_counts.R
# A measurement consists of sorted autosomal pairs and a named list
# of BED intervals from 29c10. Every supported count is per template.
source("shared/formats.R")
source("29_coding/gene_regions.R")
modes <- c("map30","all","unique","short","mono","long","overlap")
span_modes <- c("map30","unique","mono","all")
block_modes <- c("map30","unique")
gene_modes <- c("map30","unique","mono")
flank_modes <- c("map30","unique","mono","short","long")
radii <- c(core=200L,near=500L,local=2000L,wide=10000L)

# This study uses the left of the two central bases of an even
# fragment. The RING1B core test used the right one. The MAPQ field
# is the smaller of the two mate qualities in both comparisons.
eligible_templates <- function(x) {
  stopifnot(all(x$span>0L),all(x$left>=0L),!is.unsorted(x$left))
  n <- nrow(x)
  same <- x$left[-1L]==x$left[-n] & x$span[-1L]==x$span[-n]
  stopifnot(all(diff(x$mapq)[same]>=0L))
  last <- c(!same,TRUE)
  high <- x$mapq>=30L
  flags <- list(map30=high,all=rep(TRUE,n),unique=high & last,
          short=high & x$span<120L,mono=high & x$span>=120L & x$span<=220L,
          long=high & x$span>220L,overlap=high)
  # For genes the old implementation filtered before deduplication.
  # Require the same number of unique pairs irrespective of order.
  stopifnot(uniqueN(x[high],by=c("left","span"))==sum(flags$unique))
  list(mid=x$left+(x$span-1L)%/%2L,last=x$left+x$span,flags=flags)
}
before <- function(sorted,x) findInterval(x,sorted,left.open=TRUE)
at_midpoints <- function(points,d) before(points,d$end)-before(points,d$start)
at_overlaps <- function(left,right,d) before(left,d$end)-findInterval(d$start,right)

# Independent direct predicate. A fragment cannot enter the interval
# if it starts earlier than the interval minus its maximum span.
# This reduces the scan while retaining every possible crossing mate.
check_predicate <- function(x,keep,low,high,overlap=FALSE) {
  n <- integer(length(low))
  start <- before(x$left,low-max(x$span))
  end <- before(x$left,high)
  for (j in which(end>start)) {
    i <- seq.int(start[j]+1L,end[j])
    if (overlap) {
      use <- x$left[i]<high[j] & x$left[i]+x$span[i]>low[j]
    } else {
      twice <- 2*x$left[i]+x$span[i]
      use <- twice>=2*low[j]+1 & twice<2*high[j]+1
    }
    n[j] <- sum(use & keep[i])
  }
  n
}
check_rows <- function(x,keep,d,obs,i,overlap=FALSE) {
  expected <- check_predicate(x,keep,d$start[i],d$end[i],overlap)
  if (any(expected!=obs[i])) {
    print(data.frame(d[i],expected,observed=obs[i]))
    stop("A direct predicate and the counted support disagree")
  }
  length(i)
}

# Every mode receives its own autosomal depth. A template may support
# several overlapping summit windows. Coding spans and eligible blocks
# use only their own disjoint pieces.
count_regions <- function(path,expected,regions) {
  x <- as.data.table(read_parquet(path,c("ch","left","span","mapq")))
  stopifnot(nrow(x)==expected,!is.unsorted(x$ch),min(x$ch)==1L,max(x$ch)==19L)
  depths <- setNames(numeric(length(modes)),modes)
  checks <- c(sites=0L,genes=0L,blocks=0L,separate=0L,flanks=0L)
  blank <- function(d,methods) matrix(0L,nrow(d),length(methods),dimnames=list(NULL,methods))
  windows <- c(names(radii),"body")
  values <- list(sites=blank(regions$sites,as.vector(outer(modes,windows,paste,sep="_"))),
    genes=blank(regions$genes,span_modes),blocks=blank(regions$blocks,block_modes),
    separate=blank(regions$separate,gene_modes),flanks=blank(regions$flanks,flank_modes))
  boundary <- findInterval(0:19,x$ch)
  for (ch in 1:19) {
    chr <- paste0("chr",ch)
    slice <- seq.int(boundary[ch]+1L,boundary[ch+1L])
    a <- x[slice]
    f <- eligible_templates(a)
    rows <- lapply(regions,function(d)which(d$chrom==chr))
    d <- Map(function(d,i)d[i],regions,rows)
    region <- lapply(radii,function(r)
      data.table(start=d$sites$center-r,end=d$sites$center+r+1L))
    region$body <- d$sites[,.(start,end)]
    stopifnot(all(f$last<=seqlengths_mm10[chr]))
    direct <- list(
      genes=d$genes[,.I[.N%/%2L+1L],by=scope]$V1,
      blocks=which(d$blocks$block>=0L),
      separate=nrow(d$separate)%/%2L+1L,
      flanks=d$flanks[,.I[.N%/%2L+1L],by=.(region,side)]$V1)
    b <- length(direct$blocks)
    direct$blocks <- direct$blocks[c(1L,b%/%2L+1L,b)]
    for (method in modes) {
      keep <- f$flags[[method]]
      depths[method] <- depths[method]+sum(keep)
      if (method=="overlap") {
        left <- a$left[keep]
        right <- sort(f$last[keep],method="radix")
      } else {
        points <- sort(f$mid[keep],method="radix")
      }
      # A clipped template counts at any overlap only in the
      # explicit overlap sensitivity. Other counts use the midpoint.
      for (area in names(region)) {
        y <- region[[area]]
        obs <- if (method=="overlap") at_overlaps(left,right,y) else at_midpoints(points,y)
        values$sites[rows$sites,paste(method,area,sep="_")] <- obs
        if (method %in% c("map30","unique","overlap") && area=="local") {
          i <- c(nrow(y)%/%3L,nrow(y)%/%2L)+1L
          checks["sites"] <- checks["sites"]+check_rows(a,keep,y,obs,i,method=="overlap")
        }
      }
      for (area in names(direct)) {
        if (!method %in% colnames(values[[area]])) next
        y <- d[[area]]
        obs <- at_midpoints(points,y)
        values[[area]][rows[[area]],method] <- obs
        checks[area] <- checks[area]+check_rows(a,keep,y,obs,direct[[area]])
      }
    }
  }
  stopifnot(depths["all"]==expected,depths["map30"]==sum(depths[c("short","mono","long")]),
            all(values$sites[,"map30_local"]==rowSums(values$sites[,c("short_local","mono_local","long_local")])),
            all(values$flanks[,"map30"]==rowSums(values$flanks[,c("short","mono","long")])))
  list(depths=depths,checks=checks,values=values)
}
