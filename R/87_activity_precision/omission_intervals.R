# 87_activity_precision/omission_intervals.R
# Report an interval only when all 19 chromosome estimates exist.
# A date range is a separate sensitivity and requires every eligible
# date omission to fit. Both use the full-data estimate as the point.
source("87_activity_precision/partial_slopes.R")
summarize_omissions <- function(d,band_test=FALSE) {
  keys <- c("model","method","target","term")
  tag <- do.call(paste,d[keys])
  central <- d$omit=="all"
  x <- d[central,setdiff(names(d),"omit")]
  names_order <- tag[central]
  stopifnot(!anyDuplicated(names_order))
  by_chr <- vapply(autosomes,function(chr) {
    i <- which(d$omit==chr)
    stopifnot(length(i)==nrow(x),!anyDuplicated(tag[i]))
    i[match(names_order,tag[i])]
  },integer(nrow(x)))
  stopifnot(!anyNA(by_chr))
  valid <- matrix(d$valid[by_chr],ncol=19L)
  all_chromosomes <- rowSums(valid)==19L
  if (band_test) {
    x$n_valid <- rowSums(valid)
  } else {
    x$genome_ok <- rowSums(valid)
    dates <- which(!central & !d$omit %in% autosomes)
    index <- match(tag[dates],names_order)
    x$datetests <- tabulate(index,nbins=nrow(x))
    x$date_ok <- tabulate(index[d$valid[dates]],nbins=nrow(x))
    complete <- x$datetests>0 & x$datetests==x$date_ok
    choices <- split(dates,factor(index,levels=seq_len(nrow(x))))
  }
  measures <- if (band_test) c("slope","partial_r","std_effect") else statistics
  for (k in measures) {
    y <- matrix(d[[k]][by_chr],ncol=19L)
    half <- 2.100922*sqrt(18*rowMeans((y-rowMeans(y))^2))
    half[!all_chromosomes] <- NA_real_
    x[[paste0(k,"_lo")]] <- x[[k]]-half
    x[[paste0(k,"_hi")]] <- x[[k]]+half
    if (!band_test) {
      low <- high <- rep(NA_real_,nrow(x))
      bounds <- vapply(choices[complete],function(i) range(d[[k]][i]),numeric(2L))
      low[complete] <- bounds[1, ]
      high[complete] <- bounds[2, ]
      x[[paste0(k,"_date_min")]] <- low
      x[[paste0(k,"_date_max")]] <- high
    }
  }
  x
}
