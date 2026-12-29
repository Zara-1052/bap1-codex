# 31_panels/section_31b4b_ranked_contacts.R
# Did the contact anchors use the same BigWig means as the PC1 shifts?
# Unit  a full 25 kb window used in 39p1 or a control RING1B bin in 39v1
# Inputs  three control BigWigs and the bin grid from 31b4
# Outputs  tables/homer/summary_{windows.tsv.gz,sources.tsv}
# Working directory  research/R. Rscript 31_panels/section_31b4b_ranked_contacts.R

library(data.table)
source("shared/precision.R")
source("shared/decimal_input.R")
source("30_loops/acetylation_signal.R")
setDTthreads(1L)
root <- file.path(Sys.getenv("LAB_RS","/data2/rs_256"),"hic/ref_bigwigs")
out <- "31_panels/tables/homer"
tracks <- c(adult_K27me3="H3K27me3Ctrl.bw",P13_K27me3="P12_H3K27me3_ctrl.bw",
            adult_RING1B="RING1B/RING1B_WT_merged.bw")
window <- 25000L
positions <- readRDS(file.path(out,"adult_K27ac_ctrl.rds"))
keys <- c("chrom","start","end")

# 31b4b.1  Divide weighted signal by the stored valid-base counts
# Each of these files uses the second stored summary for a full 25 kb
# query. Retain the fractional first and last component of every window.
# A summary hole is distinguishable from a measured zero in the results.
score_windows <- function(d,summary) {
    first <- findInterval(d$start,summary$end)+1L
    last <- findInterval(d$end,summary$start,left.open=TRUE)
    observed <- first<=last
    d[,value := NA_real_]
    if (any(observed)) {
        within <- mean_at_arms(d[observed],summary,summary_layer=TRUE)
        d[observed,value := within$signal]
    }
    d
}
records <- checks <- list()
for (name in names(tracks)) {
    path <- file.path(root,tracks[name])
    layer <- read_ac_zoom(path,2L)
    stopifnot(layer$span<=window/2,layer$next_span>window/2)
    full <- positions[end-start==window,..keys]
    bins <- rbindlist(lapply(unique(full$chrom),function(ch) {
        score_windows(full[chrom==ch],layer$rows[chrom==ch])
    }))
    bins[,missing := !is.finite(value)]
    bins[missing==TRUE,value:=0]
    bins[,partial := FALSE]
    # The H3K27me3 network excludes short terminal bins. The RING1B
    # ranking used all Cooler bins. Check the residual length explicitly.
    if (name=="adult_RING1B") {
        last <- positions[end-start<window,..keys]
        track <- reticulate::import("pyBigWig",convert=FALSE)$open(path)
        last[,value := vapply(seq_len(.N),function(i) {
            q <- reticulate::py_to_r(track$stats(chrom[i],as.integer(start[i]),as.integer(end[i]),type="mean"))
            if (is.null(q[[1]])) NA_real_ else q[[1]]
        },numeric(1))]
        track$close()
        last[,missing := !is.finite(value)]
        last[missing==TRUE,value:=0]
        last[,partial := TRUE]
        bins <- rbind(bins,last)
    }
    bins[,export := reparse_decimal(data.frame(value=value))$value]
    bins[,order_id := positions[bins,on=keys,which=TRUE]]
    stopifnot(!anyNA(bins$order_id),!anyDuplicated(bins$order_id))
    setorder(bins,order_id)
    records[[name]] <- bins
    checks[[name]] <- bins[,.(name,summary_bp=layer$span,positions=.N,absent=sum(missing),
                         terminal=sum(partial),nonzero=sum(value!=0),path,
                         sha256=digest::digest(file=path,algo="sha256"))]
    print(checks[[name]])
}
write_precise(rbindlist(records,idcol="track"),file.path(out,"summary_windows.tsv.gz"))
write_precise(rbindlist(checks),file.path(out,"summary_sources.tsv"))
cat("Saved full-window contact scores and terminal-bin handling in",out,"\n")
