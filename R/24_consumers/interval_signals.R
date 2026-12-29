# 24_consumers/interval_signals.R
# Measure native runs at independently specified, zero-based [start,end)
# coordinates. R controls overlap widths, denominators and genotype contrasts.
source("shared/measurements.R")
source("shared/precision.R")
source("shared/decimal_input.R")

# BigWig sums use a float32 multiply for each clipped run. The laboratory
# coverage route instead multiplies using a double-precision value. Return
# both integrations from the same overlap list. Missing bases contribute 0.
region_signals <- function(path,locations) {
  stopifnot(all(locations$end>locations$start),all(locations$start>=0))
  query <- as_bed_ranges(locations)
  regions <- GenomicRanges::reduce(query,ignore.strand=TRUE)
  bw <- rtracklayer::import.bw(path,which=regions)
  hits <- GenomicRanges::findOverlaps(query,bw,ignore.strand=TRUE)
  i <- S4Vectors::queryHits(hits)
  j <- S4Vectors::subjectHits(hits)
  lo <- pmax(locations$start[i],IRanges::start(bw)[j]-1L)
  hi <- pmin(locations$end[i],IRanges::end(bw)[j])
  bp <- hi-lo
  width <- locations$end-locations$start
  sum_by_query <- function(value) {
    y <- numeric(nrow(locations))
    if (length(value)) {
      total <- rowsum(value,i,reorder=FALSE)
      y[as.integer(rownames(total))] <- total[,1L]
    }
    y
  }
  covered <- sum_by_query(bp)
  if (any(covered>width)) {
    print(locations[which(covered>width)[1L],])
    stop("A native run contributes twice at this interval")
  }
  area <- bw$score[j]*bp
  direct <- sum_by_query(float32(area))
  regular <- sum_by_query(area)
  data.table(covered=covered,area=direct,mean=direct/width,coverage_mean=regular/width)
}

# ETV1 sensitivity has two distinct units. Direction counts use each
# site's log ratio with a pseudocount. The overall effect averages logs
# of each library's mean without adding the pseudocount.
etv_effect <- function(signal,ctrl,mut,pseudocount) {
  control <- rowMeans(signal[,ctrl,drop=FALSE])
  mutant <- rowMeans(signal[,mut,drop=FALSE])
  changes <- log2((mutant+pseudocount)/(control+pseudocount))
  levels <- log2(colMeans(signal))
  list(site=changes,level=levels,effect=mean(levels[mut])-mean(levels[ctrl]))
}

# Five-decimal factors are retained for the corresponding historical
# verification. A second calculation uses the full precision in 24ac.
native_factor <- function(table,mark,pair,rounded=TRUE) {
  x <- table$log2_factor[table$set==mark & table$pair==pair]
  stopifnot(length(x)==1L)
  if (rounded) as.numeric(sprintf("%.5f",x)) else x
}

