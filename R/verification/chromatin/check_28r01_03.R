source("verification/chromatin/compare_tables.R")
out <- "28_redteam/tables"
source_dir <- "../reviews/opus_redteam"
reference <- file.path(source_dir,"results")
read_result <- function(folder,name) fread(file.path(folder,name),sep="\t",na.strings=c("NA",""),integer64="double")
fresh <- function(name) read_result(out,name)
archived <- function(name) read_result(reference,name)
# Heights were exported in decimal after binary32 decoding. Allow a
# binary64 read/write difference and an extra 1e-13 for log ratios.
# Totals permit relative 1e-14, a few units on the final binary digit.
counts <- fresh("percentile_counts.tsv")
lab_log <- readLines(file.path(source_dir,"logs/claim1_gate.log"))
auto_log <- readLines(file.path(source_dir,"logs/claim1_quantiles.log"))
stopifnot(sprintf("lab set: %d bins (union-nonzero %d, masked %d)",sum(counts$lab_set),sum(counts$union),
                  sum(counts$masked))==lab_log[1],
          sprintf("union-nonzero readable bins %d of %d",sum(counts$readable_union),
                  sum(counts$readable))==auto_log[1])
print(counts[,lapply(.SD,sum),.SDcols=-"chrom"])
# Reconcile the lab population with the independent 24e2 chromosome
# frequencies and support, including masked positions and chromosome X.
for (chr in counts$chrom) {
  h <- readRDS(file.path(out,"bins",paste0(chr,".rds")))$distribution
  q <- readRDS(file.path("24_scale/tables/trace/chromosomes",paste0(chr,".rds")))$frequency
  by_height <- function(d) d[,.(n=sum(bins)),by=.(lib,lab,height)][order(lib,lab,height)]
  a <- by_height(h[masked==FALSE])
  b <- by_height(q[type=="rnorm"])
  if (!identical(as.data.frame(a),as.data.frame(b))) {
    print(head(a[!b,on=names(a)]))
    stop("different histograms on ",chr)
  }
  cat(chr,nrow(a),"exact lab frequencies\n")
}
for (stem in c("gate_quantiles","track_quantiles","top1pct_composition","gate_offsets","implied_offsets")) {
  name <- paste0("claim1_",stem,".tsv")
  table <- fresh(name)
  key <- if ("lib" %in% names(table)) "lib" else "statistic"
  numeric <- setdiff(names(table),c(key,"genotype","date"))
  thresholds <- if (key=="statistic") setNames(rep(list(0),length(numeric)),numeric) else list()
  compare_tables(paste0("28r_",stem),table,archived(name),key,numeric,
                 atol=1e-13,rtol=1e-14,thresholds=thresholds)
}
# The paired t ratio and individual gaps are quoted only to one and
# two decimals in the source review. Compare at that reported precision.
gaps <- fresh("spike_gaps.tsv")
t <- fresh("spike_summary.tsv")
stopifnot(all(round(gaps$difference,2)==c(.28,.75,.59,.38)),
          round(t$t,1)==4.7,round(t$mean_gap,2)==.50,t$df==3L)
print(t)
