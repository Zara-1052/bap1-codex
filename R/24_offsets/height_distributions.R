# 24_offsets/height_distributions.R
# Read one chromosome of a 50 bp signal track. Original BigWig runs
# carry single-precision heights. Expand them only after checking the grid.
source("shared/precision.R")
source("22_ubiquitin/bin_annotations.R")
read_signal_runs <- function(path,chr,size) {
  region <- GenomicRanges::GRanges(chr,IRanges::IRanges(1L,size))
  runs <- rtracklayer::import.bw(path,which=region)
  if (GenomeInfoDb::seqlengths(runs)[[chr]]!=size) stop("Length mismatch for ",path," on ",chr)
  x <- data.table(start=IRanges::start(runs)-1L,end=IRanges::end(runs),height=runs$score)
  bad <- which(x$start%%50L!=0L | x$start>=x$end | x$end>size |
               x$start<shift(x$end,fill=0L) | !is.finite(x$height))
  if (length(bad)) {
    print(x[bad[1L]])
    stop("Check signal run boundaries at ",path," ",chr)
  }
  x
}

# Keep explicit gaps at zero and give the final partial bin its recorded
# height. A separate base-level total uses its actual physical width.
expand_signal <- function(x,n) {
  first <- x$start%/%50L+1L
  last <- ceiling(x$end/50L)
  copies <- last-first+1L
  value <- rep(x$height,copies)
  if (length(value)==n && all(first==c(1L,head(last,-1L)+1L))) return(value)
  z <- numeric(n)
  z[sequence(copies,from=first)] <- value
  z
}

# Tabulations count every retained occurrence of a height. Interpolating
# the two adjacent order statistics gives the type-7 sample quantile
# without ever materializing a genome-wide 50 bp vector.
frequency <- function(x) {
  y <- unique(x)
  data.table(height=y,bins=tabulate(match(x,y),length(y)))
}
quantiles <- function(tab,probs) {
  ordered <- tab[,.(bins=sum(bins)),by=height][order(height)]
  n <- sum(ordered$bins)
  stopifnot(n>0L)
  rank <- probs*(n-1L)
  lower <- floor(rank)
  cumulative <- cumsum(ordered$bins)
  lo <- ordered$height[1L+findInterval(lower,cumulative)]
  hi <- ordered$height[1L+findInterval(ceiling(rank),cumulative)]
  lo+(rank-lower)*(hi-lo)
}

# Read each library once for this chromosome. This step combines all
# assay replicates before applying the manual mask. The laboratory
# percentile includes chrX, but every reported signal total omits it.
measure_layer <- function(paths,chr,mask) {
  values <- vector("list",length(paths))
  totals <- list()
  positive <- logical(mask$n)
  non_n <- as.integer(mask$non_n)
  readable <- non_n>=25L
  unmasked <- readable & !mask$inclusive
  for (i in seq_along(paths)) {
    runs <- read_signal_runs(paths[i],chr,mask$length)
    y <- expand_signal(runs,mask$n)
    values[[i]] <- y
    positive <- positive | y>0
    totals[[i]] <- data.table(path=paths[i],chrom=chr,
          T_read=if (chr=="chrX") 0 else 50*sum(y[readable]),
          T_nonN=if (chr=="chrX") 0 else sum(y*non_n),
          T_auto=if (chr=="chrX") 0 else 50*sum(y),
          T_read_nomask=if (chr=="chrX") 0 else 50*sum(y[unmasked]),
          T_all=if (chr=="chrX") 0 else sum(runs$height*(runs$end-runs$start)),
          T_opusbins64=if (chr=="chrX") 0 else 50*sum(y[mask$opus]),
          nonzero_bins=sum(y>0))
  }
  keep <- positive & !mask$inclusive
  counts <- lapply(values,function(y) frequency(y[keep]))
  list(values=values,totals=rbindlist(totals),distributions=counts,kept=sum(keep))
}

# Store one compact frequency table per chromosome and track. A base
# file is the input to the last normalization. It may itself have been
# scaled previously. The plotted-to-base ratio uses autosomal bins
# with input height at least one to limit rounding error.
chromosome_measurements <- function(info,chr,mask_dir) {
  mask <- readRDS(file.path(mask_dir,paste0(chr,".rds")))
  plotted <- measure_layer(info$path,chr,mask)
  plot_totals <- plotted$totals
  plot_totals[,`:=`(track=info$track,which="plotted",n_bins_kept=plotted$kept)]
  answer <- list(plotted=plotted$distributions,totals=plot_totals)
  if (all(info$base_path!="")) {
    base <- measure_layer(info$base_path,chr,mask)
    base_totals <- base$totals
    base_totals[,`:=`(track=info$track,which="base",n_bins_kept=base$kept)]
    answer$totals <- rbind(plot_totals,base_totals)
    answer$base <- base$distributions
    if (chr!="chrX") {
      answer$ratios <- lapply(seq_len(nrow(info)),function(i) {
        x <- base$values[[i]]
        y <- plotted$values[[i]]
        ok <- x>=1
        frequency(y[ok]/x[ok])
      })
    }
  } else stopifnot(all(info$base_path==""))
  answer
}

