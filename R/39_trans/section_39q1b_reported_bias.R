# 39_trans/section_39q1b_reported_bias.R
# How did the old FitHiC2 logs describe bias quality and the trans null?
# Unit  one autosomal 100 kb fragment record and one merged map
# Inputs  39p2 original depth, per-bin weights and unthinned counts
# Outputs  tables/initial_bias_summary.tsv
# Working directory  research/R. Rscript 39_trans/section_39q1b_reported_bias.R
# Historical branch. For the normalized audit see 39q2.

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "39_trans/tables"
fragments <- fread(file.path(out,"full_bin_bias.tsv.gz"),na.strings="NA")
depth <- fread(file.path(out,"raw_depth.tsv"))
limits <- c(.5,2)
percentiles <- c(.05,.5,.95)

# 39q1b.1  Remove placeholder ones for printing the quantiles only
# The original reader's default quantile interpolation used alpha and
# beta both equal to 0.4. These three numbers were logged. Actual
# exclusions used the fixed limits above, never the observed percentiles.
bias_quantiles <- function(values) {
    x <- sort(values[values!=1])
    h <- length(x)*percentiles+.4+percentiles*(1-.4-.4)
    below <- floor(h)
    f <- h-below
    (1-f)*x[below]+f*x[below+1L]
}
adult <- fragments[id=="adult_ctrl"]
print(bias_quantiles(adult$raw_bias_written))
print(adult[,.(n=.N,median_after=median(matched_bias_written,na.rm=TRUE)),by=finite])

# 39q1b.2  The trans prior uses observed nonzero pairs
# Count all unordered pairs of usable fragments on different autosomes
# as a separate diagnostic. A zero-coverage bin is absent here, even if
# the bias table included a row carrying one as its placeholder.
summaries <- list()
for (name in depth$id) {
    b <- fragments[id==name]
    map <- depth[id==name]
    x <- b$raw_bias_written
    q <- bias_quantiles(x)
    positive <- b[full_coverage>0,.N,by=chrom]
    possible <- sum(as.numeric(positive$N)*(sum(positive$N)-positive$N))/2
    excluded <- is.na(x) | x<limits[1L] | x>limits[2L]
    summaries[[name]] <- data.table(id=name,bins=nrow(b),omitted_ones=sum(x==1),
           discarded=sum(excluded),p05=q[1],median=q[2],p95=q[3],positive=sum(positive$N),
           possible_pairs=possible,observed_pairs=map$inter_pairs,contacts=map$inter_sum,
           prior=1/map$inter_pairs,possible_prior=1/possible,depth_prior=1/map$inter_sum)
}
diagnostics <- rbindlist(summaries)
print(diagnostics)
write_precise(diagnostics,file.path(out,"initial_bias_summary.tsv"))
cat("Saved the initial bias and trans-pair diagnostics in",out,"\n")
