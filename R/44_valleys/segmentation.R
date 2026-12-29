# 44_valleys/segmentation.R
# The zero-based C is followed by four pairs of depth and modified count.
read_discovery <- function(chr, folder = "44_valleys/controls") {
  path <- file.path(folder,paste0(chr,".bin"))
  n <- file.size(path) / 36
  stopifnot(n == floor(n))
  groups <- c("P12_1","P12_2","adult_1","adult_2")
  labels <- c("pos", as.vector(rbind(paste0(groups,"_depth"),paste0(groups,"_mod"))))
  data <- matrix(readBin(path,integer(),n=n*9,size=4L,endian="little"),ncol=9,
                 dimnames=list(NULL,labels))
  stopifnot(all(diff(data[,"pos"])>0))
  data
}

# Remove short runs below cutoff, then fill short gaps after merging the
# remaining stretches. Reversing this order would join unsupported islands.
change_short_runs <- function(x, value, minimum) {
  runs <- rle(x)
  switch <- runs$values == value & runs$lengths < minimum
  runs$values[switch] <- !value
  inverse.rle(runs)
}
low_segments <- function(raw, chr, group, threshold, minimum = 7L, depth = 5L) {
  covered <- raw[,paste0(group,"_depth")] >= depth
  total <- raw[covered,paste0(group,"_depth")]
  modified <- raw[covered,paste0(group,"_mod")]
  positions <- raw[covered,"pos"]
  fractions <- modified / total
  # Use the S4Vectors three-site running mean, including the package's
  # constant edge convention. The cutoff comparison is strict.
  smoothed <- S4Vectors::runmean(S4Vectors::Rle(fractions),k=3L,endrule="constant")
  initial <- as.logical(smoothed < threshold)
  supported <- change_short_runs(initial,TRUE,minimum)
  low <- change_short_runs(supported,FALSE,minimum)
  runs <- rle(low)
  last <- cumsum(runs$lengths)
  first <- last - runs$lengths + 1L
  i <- first[runs$values]
  j <- last[runs$values]
  # Round ties to even in one-based coordinates. Convert the inclusive
  # start to zero based, keeping the final included one-based coordinate.
  plus <- positions + 1L
  start <- round((plus[pmax(1L,i-1L)] + plus[i]) / 2) - 1L
  end <- round((plus[j] + plus[pmin(length(plus),j+1L)]) / 2)
  bounds <- site_bounds(positions,start,end)
  stopifnot(all(bounds$n >= minimum), all(head(end,-1) <= tail(start,-1)))
  # Reference CG count requires both bases. The segmentation count
  # is the number of depth-eligible C positions inside the interval.
  cg <- site_bounds(raw[,"pos"],start,end-1L)$n
  n <- bounds$n
  N <- site_sum(total,bounds)
  M <- site_sum(modified,bounds)
  data.frame(chrom=chr,start,end,cg,n,N,M,pmeth=M/N,type=ifelse(cg>=30L,"UMR","LMR"),
             site_mean=site_mean(fractions,bounds),first=positions[bounds$left+1L],
             last=positions[bounds$right])
}
