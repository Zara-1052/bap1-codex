# 92_provenance/identity.R
# Helpers for the comparisons of plotted signal with independent public
# fragment profiles. Matrix rows are windows and columns are preparations.
suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
source("shared/formats.R")
source("shared/intervals.R")
source("shared/precision.R")

# Within a set of columns, remove the same-genotype mean log signal at
# each position. This operation does not assume any one-to-one numbering.
remove_genotype <- function(signal,genotype) {
    centred <- signal
    for (g in unique(genotype)) {
        ix <- which(genotype==g)
        x <- signal[,ix,drop=FALSE]
        centred[,ix] <- x-rowMeans(x)
    }
    centred
}

# Return all observed pairwise correlations, including cross-genotype
# pairs. Track labels and public dates remain independent until this join.
identity_pairs <- function(plotted,public) {
    rho <- cor(plotted,public,method="pearson")
    data.table(track=rep(colnames(plotted),ncol(public)),library=rep(colnames(public),each=ncol(plotted)),
               r=as.vector(rho))
}

# pyBigWig supplies native file summaries with its normal zoom-level
# selection. The historical queries used this mode even on long peaks.
# Expose gaps here. The analyses using these queries replace gaps by zero.
track_bins <- function(path,chr,length,width) {
    handle <- reticulate::import("pyBigWig",convert=FALSE)$open(path)
    on.exit(handle$close())
    stopifnot(reticulate::py_to_r(handle$chroms(chr))==length)
    n <- as.integer(length%/%width)
    x <- handle$stats(chr,0L,n*width,nBins=n,type="mean",exact=FALSE,numpy=TRUE)
    a <- as.numeric(reticulate::py_to_r(x))
    stopifnot(length(a)==n)
    a
}
