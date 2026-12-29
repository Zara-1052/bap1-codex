# From research/R run Rscript verification/rna/probe_65ga04.R
suppressPackageStartupMessages({library(GenomicRanges);library(Rsamtools)})
source("65_gst_runs/input_tables.R")
lib <- gst_libraries()
tiles <- read_gst("length_windows.tsv")
query <- GRanges(tiles$chrom,IRanges(tiles$start0+1L,tiles$end))
bam <- sort(lib$bam,method="radix")[1]
file <- BamFile(bam)
open(file)
for (conn in list(file,file,bam)) {
  d <- scanBam(conn,param=ScanBamParam(which=query,what=c("flag","mapq","isize")))
  print(names(d[[1]]))
  f <- unlist(lapply(d,"[[","flag"))
  q <- unlist(lapply(d,"[[","mapq"))
  print(head(d[[1L]]$flag))
  print(table(bitwAnd(f,0x42L)==0x42L,bitwAnd(f,0x900L)==0L,q>=15))
  print(sum(bitwAnd(f,0x42L)==0x42L & bitwAnd(f,0x900L)==0L & q>=15))
}
close(file)
