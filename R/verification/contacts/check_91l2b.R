# Rscript verification/contacts/check_91l2b.R
# Verify the lower-than-120 selection by independent Parquet columns.
# The two logged peak counts have no archived coordinate files.
source("verification/contacts/compare.R")
source("91_alignment/paired_reads.R")
folder <- "91_alignment/tables/short"
log <- readLines("../reviews/opus_audit/align_filters/logs/mecp2_lt120_probe.log")
record <- fread(file.path(folder,"count_comparison.tsv"))
counts <- fread(file.path(folder,"span_distribution.tsv"))
observed <- as.data.table(read_parquet(paired_path("MeCP2adult_S1ctrl1"),
                       c("ch","left","span","mq1","mq2")))
independent <- observed[ch %in% 1:21 & mq1>=0 & mq2>=0]
tally <- independent[,.(n=.N,used=span[1]<=119L),by=span][order(span)]
stopifnot(all(record$retained==independent[span<=119L,.N]),
          all(record$available==nrow(independent)),
          all(record$limit_excluded_bp==120L),counts[span==120L,n]>0)
printed <- fread(text=paste(log[2:3],collapse="\n"),header=FALSE)
checks <- list(lengths=check_columns(counts,tally,"full span distribution","span"),
    calls=check_columns(record,printed[,.(q=V2,short_peaks=V4)],"published short peak counts","q"))
for(mode in record$mode) {
    tag <- paste0("MeCP2adult_S1ctrl1_short_",mode)
    fit <- readRDS(file.path(folder,paste0(tag,".rds")))
    stopifnot(!any(fit$peaks$start>=fit$peaks$end),
              nrow(fit$peaks)==record[mode==fit$summary$mode,short_peaks])
}
write_comparisons(checks,"91l2b.tsv")
