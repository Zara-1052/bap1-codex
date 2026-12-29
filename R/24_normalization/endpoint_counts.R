# 24_normalization/endpoint_counts.R
# Count endpoint pairs, not reads. Panel identities and territory labels
# are supplied by 24na. Keep original row order for the thinning draws.
source("24_normalization/territories.R")

usable_fragments <- function(sample,unique_esc=FALSE) {
  if (sample$system=="adult") {
    raw <- as.data.table(read_parquet(sample$path,c("ch","left","span","mapq")))
    original <- nrow(raw)
    passed <- raw[mapq>=30L & ch %in% 1:19,.(ch=as.integer(ch),left=as.integer(left),span=as.integer(span))]
    # Keep the first occurrence of a pair after the quality filter.
    f <- passed[!duplicated(passed,by=c("ch","left","span"))]
    n_passed <- nrow(passed)
    f[,mid:=left+span%/%2L]
  } else {
    raw <- readRDS(sample$path)
    original <- nrow(raw)
    n_passed <- nrow(raw)
    stopifnot(original==sample$autosomes)
    if (unique_esc) raw <- raw[duplicate==FALSE]
    f <- raw[,.(ch,left,span,mid=left+(span-1L)%/%2L)]
  }
  stopifnot(all(f$ch %in% 1:19),all(f$span>0 & f$left>=0))
  list(data=f,original=original,passed=n_passed)
}

# Draw once per fragment, in its original post-filter order. Store the
# selected indices relative to that ordered population. No resampling
# of genomic bins or regrouping before drawing is allowed in this test.
thin_fragments <- function(n,target,seed) {
  np <- reticulate::import("numpy",convert=FALSE)
  probability <- round(target/n,5L)
  stopifnot(probability<=1)
  rng <- np$random$default_rng(as.integer(seed))
  draws <- as.numeric(reticulate::py_to_r(rng$random(as.integer(n))))
  list(sample=which(draws<probability),probability=probability)
}
pack_selection <- function(x) packBits(as.raw(c(x,rep(FALSE,(-length(x))%%8L))),type="raw")
unpack_selection <- function(bits,n) as.logical(rawToBits(bits)[seq_len(n)])

# Count full fragments touching a 50 bp bin. This coverage can include
# a fragment whose midpoint lies outside the readable mask.
span_coverage <- function(f,n) {
  first <- f$left%/%50L+1L
  after <- pmin((f$left+f$span-1L)%/%50L+2L,n+1L)
  coverage <- cumsum(tabulate(first,n)-tabulate(after,n))
  stopifnot(all(coverage>=0L))
  pmin(coverage,65535L)
}

# The historical TMM peak rows used all kept midpoints. The verification
# initially included only those in readable territory. Keep both routes.
assign_peaks <- function(x,points,readable) {
  index <- findInterval(points,x$start)
  inside <- index>0L & points<x$end[pmax(1L,index)]
  list(all=tabulate(index[inside],nrow(x)),readable=tabulate(index[inside & readable],nrow(x)))
}

# Return class and overlay counts, 1 kb midpoint counts, peak counts
# and the ingredients for exact coverage percentiles. A bit per 50 bp
# bin suffices for the union. Heights are counted in an integer histogram.
count_chromosome <- function(f,territory,peaks,hox,system) {
  n <- length(territory$class)
  index <- f$mid%/%50L+1L
  if (any(index>n)) {
    print(f[which(index>n)[1L]])
    stop("Midpoint outside the chromosome")
  }
  readable <- territory$readable[index]
  label <- as.integer(territory$class[index])
  label[!readable] <- 7L
  overlay <- if (system=="adult") tabulate(as.integer(territory$overlay[index[readable]])+1L,4L) else integer(4L)
  counts <- tabulate(label+1L,8L)
  core <- sum(vapply(seq_len(nrow(hox)),function(i)
          sum(readable & f$mid>=hox$start[i] & f$mid<hox$end[i]),numeric(1L)))
  stats <- c(setNames(counts,paste0("n_",class_names)),setNames(overlay,paste0("n_ov_",overlay_names)),
             n_hox=core,n_far100=sum(territory$far[index]),n_far100_nodb=sum(territory$far_nodb[index]),
             n_far100_check=sum(territory$far_check[index]),N=sum(readable))
  kb <- tabulate(f$mid[readable]%/%1000L+1L,nrow(territory$bins1))
  stopifnot(sum(kb)==sum(readable))
  peak_counts <- assign_peaks(peaks,f$mid,readable)
  coverage <- span_coverage(f,n)
  positive <- coverage>0L
  heights <- lapply(territory$masks,function(mask) {
    x <- coverage[positive & !mask]
    tabulate(x,nbins=if (length(x)) max(x) else 0L)
  })
  list(stats=stats,kb=kb,pk=peak_counts$all,pk_readable=peak_counts$readable,
       occupied=pack_selection(positive),hist=heights)
}

