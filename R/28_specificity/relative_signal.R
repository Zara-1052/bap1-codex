# 28_specificity/relative_signal.R
# The source counts each fragment once, uses one shared denominator per
# genotype × date and combines dates with equal weight. Holding out a
# date does not change the whole-library denominator for that date.
source("shared/formats.R")
np <- reticulate::import("numpy",convert=FALSE)

# Use the archived elementary logarithm and eight-element reduction
# for historical ordering at ties. Every ratio and offset is formed in R.
log2_number <- function(x) {
  value <- as.numeric(reticulate::py_to_r(np$log2(as.numeric(x))))
  if (!is.null(dim(x))) dim(value) <- dim(x)
  value
}
power_two <- function(x) {
  value <- as.numeric(reticulate::py_to_r(np$power(2,as.numeric(x))))
  if (!is.null(dim(x))) dim(value) <- dim(x)
  value
}
measure_abundance <- function(mut,ctrl,dates) {
  values <- 1e7*cbind(sweep(mut,2L,dates$N_mut,"/"),sweep(ctrl,2L,dates$N_ctrl,"/"))
  stopifnot(ncol(values)==8L)
  # Pairwise average of the eight genotype and collection measurements.
  ((values[,1L]+values[,2L])+(values[,3L]+values[,4L])+
       ((values[,5L]+values[,6L])+(values[,7L]+values[,8L])))/8
}
region_change <- function(mut,ctrl,dates) {
  m <- sweep(mut,2L,dates$N_mut,"/")
  c <- sweep(ctrl,2L,dates$N_ctrl,"/")
  p <- dates$pseudocount_share
  log2_number(sweep(m,2L,p,"+")/sweep(c,2L,p,"+"))
}
date_matrices <- function(d,dates) {
  extract <- function(label) as.matrix(d[,paste0(label,dates$date),with=FALSE])
  list(mut=extract("m_"),ctrl=extract("c_"))
}
offset_matrix <- function(d,dates,reference) {
  columns <- paste0("off_",reference,"_",dates$date)
  if (all(columns %in% names(d))) return(as.matrix(d[,..columns]))
  value <- dates[[paste0(reference,"_shift")]]
  stopifnot(length(value)==nrow(dates))
  matrix(rep(value,each=nrow(d)),nrow=nrow(d))
}

# Return one count for each [left,right) interval of zero-based bins.
sum_ranges <- function(prefix,left,right) prefix[right+1L]-prefix[left+1L]
quiet_bins <- function(bins,space,release) {
  label <- as.integer(bins$lab)
  outside <- if (release %in% c("local","corrected")) !(bins$cre | bins$blacklist) else !bins$cre
  if (release %in% c("float32","width_only")) outside <- rep(TRUE,length(label))
  quiet <- if (space=="q01") label<=1L else label==0L
  quiet & outside
}

# Count from a ring of quiet bins. Remove the query span plus an
# additional 5 kb on either side. A ring requires 20 kb of quiet bins.
local_offsets <- function(counts,eligible,left,right,dates,radius) {
  n <- nrow(counts)
  outer_left <- pmax(0L,left-radius)
  outer_right <- pmin(n,right+radius)
  inner_left <- pmax(0L,left-100L)
  inner_right <- pmin(n,right+100L)
  ring <- function(x) {
    prefix <- c(0L,cumsum(x))
    sum_ranges(prefix,outer_left,outer_right)-sum_ranges(prefix,inner_left,inner_right)
  }
  bins <- ring(eligible)
  total <- vapply(seq_len(ncol(counts)),function(j) ring(counts[,j]*eligible),integer(length(left)))
  total <- matrix(total,nrow=length(left),dimnames=list(NULL,colnames(counts)))
  mut <- total[,paste0("m_",dates$date),drop=FALSE]
  ctrl <- total[,paste0("c_",dates$date),drop=FALSE]
  lab <- log2_number(sweep(mut+.5,2L,dates$N_mut,"/")/sweep(ctrl+.5,2L,dates$N_ctrl,"/"))
  lab[bins<400L,] <- NA_real_
  list(offsets=lab,bins=bins)
}

# Combine all measurements for peaks or quiet windows on one chromosome.
# Counts use readable bins only. Quiet runs may span unreadable positions.
# All intervening readable bins in an accepted run are quiet by construction.
measure_intervals <- function(left,right,bins,dates,version) {
  count <- bins$counts
  stopifnot(length(left)>0L,all(left>=0L),all(right<=nrow(count)),all(left<right))
  result <- data.table::as.data.table(lapply(seq_len(ncol(count)),function(i) {
    prefix <- c(0L,cumsum(count[,i]))
    sum_ranges(prefix,left,right)
  }))
  data.table::setnames(result,colnames(count))
  pair <- date_matrices(result,dates)
  result[,T:=measure_abundance(pair$mut,pair$ctrl,dates)]
  if (version %in% c("local","corrected")) {
    for (ref in c("q01","q0")) {
      offsets <- offset_matrix(result,dates,ref)
      names <- paste0("off_",ref,"_",dates$date)
      result[,(names):=data.table::as.data.table(offsets)]
    }
    available <- quiet_bins(bins,"q01","local")
    widths <- c(local250=5000L,local1000=20000L)
    for (ref in names(widths)) {
      local <- local_offsets(count,available,left,right,dates,widths[ref])
      columns <- paste0("off_",ref,"_",dates$date)
      result[,(columns):=data.table::as.data.table(local$offsets)]
      result[,(paste0("localq_bins_",ref)):=local$bins]
    }
  }
  result
}

# Add only the historical off-chromosome spill. The unmodified 28a
# mask already clips each BED interval to its own chromosome.
historical_mask <- function(bins,chr,displaced) {
  if (nrow(displaced)) {
    rows <- displaced[chrom==chr,bin]+1L
    bins$blacklist[rows] <- TRUE
  }
  bins
}
