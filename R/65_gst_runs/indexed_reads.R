# 65_gst_runs/indexed_reads.R
# Rsamtools groups results by chromosome even when requests are in
# random order. Rejoin by the one-based closed interval before assigning
# a count. A repeated interval in two tables is the same genomic query.
query_reads <- function(path,intervals,fields) {
  requested <- paste0(as.character(seqnames(intervals)),":",start(intervals),"-",end(intervals))
  x <- scanBam(path,param=ScanBamParam(which=intervals,what=fields))
  if (!identical(sort(requested),sort(names(x)))) {
    print(head(setdiff(requested,names(x))))
    stop("Incomplete indexed BAM query in ",path)
  }
  x[match(requested,names(x))]
}
