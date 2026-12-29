# 39_trans/saddle_inputs.R
# The mark-defined contact comparisons start from a different 25 kb
# grid than the all-library common mask in chapter 39g.
source("39_trans/maps.R")
marks <- c("K119ub","K27me3","K27ac")
root <- file.path(hic_root,"cooltools/mark_saddle")
samples[, map := file.path(root,age,"data/coolers",paste0(group,"_25kb.cool"))]
folder <- file.path(out,"saddle")
dir.create(folder,showWarnings=FALSE,recursive=TRUE)
# Use the same decimal reader as the original signal tracks. This
# matters for ties at cut points. Ranking and masking are done in R.
signal_25 <- function(path,bins) {
    pd <- reticulate::import("pandas",convert = FALSE)
    x <- as.data.table(reticulate::py_to_r(pd$read_csv(path,sep="\t")))
    stopifnot(!anyDuplicated(x,by=c("chrom","start","end")))
    i <- bins[x,on=.(chrom,start,end),which=TRUE]
    if (anyNA(i)) {
        print(x[which(is.na(i))[1L]])
        stop("Unmatched track interval in ",path)
    }
    values <- rep(NA_real_,nrow(bins))
    values[i] <- x$value
    values
}
# Convert ranks to interpolated cut points with the nearer endpoint
# first. The type-7 quantile convention preserves ties in a continuous
# signal even when its first few quantiles all have value zero.
quantile_cut <- function(values,p) {
    x <- sort(values[is.finite(values)])
    index <- (length(x)-1)*p
    left <- x[floor(index)+1L]
    right <- x[ceiling(index)+1L]
    f <- index-floor(index)
    ifelse(f < .5,left+(right-left)*f,right-(right-left)*(1-f))
}
excluded <- function(b,end8=43000000L) {
    with(b,(chrom=="chr6" & start<64735000L & end>64725000L) |
           (chrom=="chr8" & start<49835000L & end>49660000L) |
           (chrom=="chr8" & start<end8 & end>30000000L))
}
corner_status <- function(label,k) {
    # Codes 1 and 2 indicate the high and low bands. Values outside
    # the 2.5% to 97.5% interval belong to neither band.
    x <- integer(length(label))
    x[label >= 41L-k & label<=40L] <- 1L
    x[label >= 1L & label<=k] <- 2L
    x
}
