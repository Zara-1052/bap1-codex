# 91_alignment/seacr.R
# No-IgG numeric branch of SEACR 1.1 on integer fragment coverage.
# Keep first and last input effects explicit. No smoothing or control
# normalization is used in these calls.
source("65_histones/03_adult/seacr_pileup.R")

# Represent positive runs as a sparse bedGraph. Keep consecutive runs
# together even when their heights differ. Compare integer AUC to the
# sum of fragment lengths, so no pileup mass can silently disappear.
positive_blocks <- function(x,chr,limit,first_row=FALSE) {
    cov <- coverage_at_peaks(x$left,x$span,rep(TRUE,nrow(x)),limit)
    widths <- S4Vectors::runLength(cov)
    values <- S4Vectors::runValue(cov)
    ends <- cumsum(widths)
    r <- data.table(start=ends-widths,end=ends,height=values)[height>0]
    r[,area:=as.numeric(end-start)*height]
    if (sum(r$area)!=sum(x$span)) stop(chr," AUC mismatch")
    block <- function(r) {
        group <- cumsum(c(TRUE,tail(r$start,-1L)>head(r$end,-1L)))
        d <- r[,.(start=first(start),end=last(end),auc=sum(area),peak=max(height)),by=group]
        d[,.(chrom=chr,start,end,auc,peak)]
    }
    records <- block(r)
    # Only the first contiguous block can be affected by the missing
    # first bedGraph row. Retain both versions for threshold calculation.
    initial <- if (first_row) block(r[-1]) else records
    list(complete=records,initial=initial,rows=nrow(r))
}

# The numeric threshold is the smallest observed value with a right-tail
# empirical frequency at most 0.01. Retain STRICTLY larger areas. The
# original script also calculated a height threshold for the unused
# relaxed setting. Preserve that threshold separately.
area_cutoff <- function(z,tail_fraction) {
    values <- sort(z,method="radix")
    p <- 1-seq_along(values)/length(values)
    values[which(p<=tail_fraction)[1L]]
}
call_blocks <- function(d,tail_fraction,initial=FALSE) {
    if (initial) d <- d[-.N]
    threshold <- area_cutoff(d$auc,tail_fraction)
    peak_threshold <- area_cutoff(d$peak,tail_fraction)
    high <- d[auc>threshold]
    # SEACR transfers the gap threshold through awk's default six
    # significant digits. Adjacent areas merge only for smaller gaps.
    gap <- as.numeric(sprintf("%.6g",mean(high$end-high$start)/10))
    changed <- c(TRUE,tail(high$chrom,-1L)!=head(high$chrom,-1L) |
                     tail(high$start,-1L)>=head(high$end,-1L)+gap)
    merged <- high[,.(chrom=first(chrom),start=first(start),end=last(end),
                     auc=sum(auc),height=max(peak),blocks=.N),by=.(group=cumsum(changed))]
    final <- if (initial) merged[-.N] else merged
    summary <- data.table(initial,blocks=nrow(d),threshold,peak_threshold,gap,
                          passing=nrow(high),peaks=nrow(final),bases=sum(final$end-final$start))
    list(regions=final,summary=summary)
}
