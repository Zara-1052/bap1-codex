# 16_external_rna/track_integrals.R
# Read a continuous signal in 10 Mb tiles and sum it over disjoint segments
# per feature. Used in 16f for original BigWigs if available. read_bigwig()
# returns single run boundaries on the BED grid, including recorded zeros.

# At point p, the area up to p includes all preceding runs plus the part
# of the current run before p. A gap contributes neither signal nor coverage.
area_to <- function(p,starts,ends,values) {
  widths <- ends-starts
  before <- c(0,cumsum(widths*values))
  index <- findInterval(p,starts)
  valid <- index > 0L
  i <- index[valid]
  result <- numeric(length(p))
  result[valid] <- before[i]+pmin(p[valid]-starts[i],widths[i])*values[i]
  result
}

integrate_track <- function(path,regions,tile = 10000000L,seed = 1307L) {
  original <- reticulate::import("pyBigWig",convert = FALSE)$open(path)
  on.exit(original$close())
  sizes <- unlist(reticulate::py_to_r(original$chroms()))
  stopifnot(reticulate::py_to_r(original$header())[["minVal"]] >= 0)
  area <- covered <- numeric(nrow(regions))
  for (chr in unique(regions$chrom)) {
    group <- which(regions$chrom == chr)
    n <- sizes[[chr]]
    stopifnot(max(regions$end[group]) <= n)
    for (left in seq.int(0L,n-1L,by = tile)) {
      right <- min(n,left+tile)
      i <- group[regions$start[group] < right & regions$end[group] > left]
      if (!length(i)) next
      signal <- read_bigwig(path,chr,left,right)
      if (!nrow(signal)) next
      a <- pmax(left,signal$start)
      b <- pmin(right,signal$end)
      y <- signal$value
      stopifnot(all(b > a),all(is.finite(y) & y >= 0),all(head(b,-1L) <= tail(a,-1L)))
      lo <- pmax(left,regions$start[i])
      hi <- pmin(right,regions$end[i])
      total <- area_to(hi,a,b,y)-area_to(lo,a,b,y)
      if (any(total < -1e-6)) stop("Negative integrated value in ",chr," at ",lo[which.min(total)])
      area[i] <- area[i]+pmax(total,0)
      observed <- rep(1,length(y))
      covered[i] <- covered[i]+area_to(hi,a,b,observed)-area_to(lo,a,b,observed)
    }
    cat(chr,length(group),"segments\n")
  }
  # Repeat the exact-sum diagnostic from the study on 80 individual
  # segments without replacement, using its PCG64 stream and counting gaps
  # as zero. The original sampling indices were not saved.
  np <- reticulate::import("numpy",convert = FALSE)
  stream <- np$random$default_rng(seed)
  sample <- as.integer(reticulate::py_to_r(stream$choice(nrow(regions),size = 80L,replace = FALSE)))+1L
  exact <- vapply(sample,function(i) {
    value <- reticulate::py_to_r(original$stats(regions$chrom[i],as.integer(regions$start[i]),
                                    as.integer(regions$end[i]),type = "sum",exact = TRUE))[[1]]
    if (is.null(value)) 0 else value
  },numeric(1))
  diagnostic <- data.frame(index = sample,regions[sample, ],direct = exact,integrated = area[sample])
  stopifnot(all(abs(exact-area[sample]) <= .01+1e-6*abs(area[sample])))
  values <- regions %>% mutate(area = area,covered = covered,length = end-start) %>%
    group_by(gene_id,feature) %>%
    summarise(area = sum(area),covered = sum(covered),length = sum(length),.groups = "drop")
  list(values = values,diagnostic = diagnostic)
}
