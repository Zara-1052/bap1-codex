# Rscript verification/contacts/check_91l4.R
source("verification/contacts/compare.R")
out <- "91_alignment/tables"
base <- "../reviews/opus_audit/align_filters/results"
a <- fread(file.path(out,"peak_recall_overlap.tsv"))
b <- fread(file.path(base,"peak_recall_overlap.tsv"))
for (v in c("bp_jaccard","frac_setting_peaks_hit_ref","frac_ref_peaks_hit_setting"))
    set(a,j=v,value=round(a[[v]]*1e4)/1e4)
checks <- list(check_columns(a,b,"all normalized peak overlaps",keys=c("lib","caller","setting")))
d <- file.path(out,"recall")
files <- list.files(d,"SEACR.rds$",full.names=TRUE)
result <- rbindlist(lapply(files,function(f) {
    x <- readRDS(f)
    a <- x$peaks
    b <- x$corrected
    lost <- a[!b,on=c("chrom","start","end")]
    gained <- b[!a,on=c("chrom","start","end")]
    stopifnot(nrow(lost)==x$summary$lost[1],nrow(gained)==x$summary$gained[1])
    x$summary
}))
edges <- fread(file.path(out,"peak_edges.tsv"))
stopifnot(nrow(result)==24L,nrow(edges)==12L)
print(result[,.(peaks=sum(peaks),lost=sum(lost),gained=sum(gained)),by=initial])
print(edges[,.(max_overlap_change=max(abs(delta_jaccard)))])
write_precise(result,"verification/contacts/91l4_boundaries.tsv")
write_comparisons(checks,"91l4.tsv")
