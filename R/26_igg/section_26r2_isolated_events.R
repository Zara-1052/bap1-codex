# 26_igg/section_26r2_isolated_events.R
# Are apparent single fragments recorded in repeated 50 bp increments?
# Unit: a signal event with at least 2 kb empty on either side.
# Inputs: 26r positive interval groups within the 1 kb extent limit.
# Outputs: tables/identity/ distributions, extent quantiles and the
# diagnostic for six bin hits with height two over 150 bp.
# Working directory: research/R
# Rscript 26_igg/section_26r2_isolated_events.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "26_igg/tables/identity"
events <- fread(file.path(out,"isolated_events.tsv.gz"))
probabilities <- c(.05,.25,.5,.75,.95)

# 26r2.1  Compare a contiguous run with two separated runs ----
# The number of apparent bin hits and the physical width capture
# different properties of a pileup. Keep events with more than two
# runs visible in the frequency table even though the original extent
# summaries used only the first two categories.
run_counts <- events[, .N,by=.(track,n_runs)][order(track,n_runs)]
run_counts[,fraction:=N/sum(N),by=track]
one <- events[n_runs==1L]
two <- events[n_runs==2L]
bin_hits <- one[, .N,by=.(track,binhits=round(binhits,1L))][order(track,-N)]
heights <- one[, .N,by=.(track,maxv)][order(track,-N)]
bin_hits[,fraction:=N/sum(N),by=track]
heights[,fraction:=N/sum(N),by=track]
widths <- rbind(one[maxv==1,.(group="single_height_1",quantile=probabilities,
                         extent=quantile(extent,probabilities,names=FALSE)),by=track],
                 two[,.(group="two_runs",quantile=probabilities,
                         extent=quantile(extent,probabilities,names=FALSE)),by=track])
print(run_counts)
print(widths)

# 26r2.2  A total of six bin hits does not identify a unique footprint ----
# Find out how often six comes from height two over three bins. Also
# report the frequency over all contiguous events.
footprints <- one[,.(single=.N,six=sum(binhits==6),
            six_height_two=mean((extent==150L & maxv==2)[binhits==6]),
            single_height_two=mean(extent==150L & maxv==2)),by=track]
print(footprints)
write_precise(run_counts,file.path(out,"runs.tsv"))
write_precise(bin_hits,file.path(out,"bin_hits.tsv"))
write_precise(heights,file.path(out,"heights.tsv"))
write_precise(widths,file.path(out,"event_widths.tsv"))
write_precise(footprints,file.path(out,"footprints.tsv"))
cat("Saved isolated event diagnostics in",out,"\n")
