# 65_gst_runs/section_65ga04_bam_names.R
# Which original alignment file reproduces each column of GST measurements?
# Unit    A distinct primary read name overlapping a selected GST interval.
# Inputs  65ga01 library paths and 65ga03 sampled intervals.
# Outputs 65_gst_runs/tables/ sampled_counts.rds, length_observations.tsv.gz,
#         fragment_lengths.tsv and bap1_first_reads.tsv.
# From research/R in mariner_env on EC2 run
# Rscript 65_gst_runs/section_65ga04_bam_names.R

suppressPackageStartupMessages({library(GenomicRanges);library(Rsamtools)})
source("65_gst_runs/input_tables.R")
source("65_gst_runs/indexed_reads.R")
lib <- gst_libraries()
queries <- read_gst("identity_loci.tsv")
tiles <- read_gst("length_windows.tsv")
quality <- 15L
windows <- GRanges(queries$seqnames,IRanges(queries$start,queries$end))
length_gr <- GRanges(tiles$chrom,IRanges(tiles$start0+1L,tiles$end))
core <- GRanges("chr14",IRanges(c(31254033L,31243401L,31257401L),c(31256791L,31253400L,31267400L)))
ids <- order(basename(lib$bam),method="radix")
stopifnot(all(width(length_gr)==200000L))

# 1. Scan each interval independently and retain just the names of
# proper primary alignments at MAPQ 15 or higher. A template with both
# ends overlapping a window still counts only once in that window.
passing_names <- function(x) {
  primary_mapped <- bitwAnd(x$flag,0x904L)==0L
  good <- primary_mapped & bitwAnd(x$flag,2L)!=0L & x$mapq>=quality
  unique(x$qname[good])
}
example <- scanBam(lib$bam[ids[1]],param=ScanBamParam(which=windows[1],
      what=c("qname","flag","mapq")))[[1L]]
print(queries[1,])
cat(length(example$flag),"alignments and",length(passing_names(example)),"passing templates\n")

# 2. For the independent length estimate use the first mate of each
# proper primary pair in each 200 kb query. Keep the absolute template
# length, including zero if present. The Bap1 check uses MAPQ 30 and
# additionally excludes duplicates and QC failures.
length_of_template <- function(x) {
  first <- bitwAnd(x$flag,0x42L)==0x42L
  keep <- first & bitwAnd(x$flag,0x900L)==0L & x$mapq>=quality
  abs(x$isize[keep])
}
read1_count <- function(x) {
  first <- bitwAnd(x$flag,66L)==66L
  sum(first & bitwAnd(x$flag,3852L)==0L & x$mapq>=30L)
}
measure_bam <- function(i) {
  bam <- lib$bam[i]
  # A second scan of the open connection can start at EOF. Pass the
  # path so that each indexed query set gets a fresh connection.
  obs <- query_reads(bam,windows,c("qname","flag","mapq"))
  n <- vapply(obs,function(r) length(passing_names(r)),1L)
  stopifnot(length(n)==length(windows))
  segments <- query_reads(bam,length_gr,c("isize","mapq","flag"))
  tlen <- lapply(segments,length_of_template)
  total <- unlist(tlen,use.names=FALSE)
  if (!length(total)) stop("Missing sampled templates for ",bam)
  by_window <- data.frame(bam=basename(bam),window=seq_along(tlen),n=lengths(tlen),
     sum=vapply(tlen,sum,0),mean=vapply(tlen,mean,0))
  exon <- query_reads(bam,core,c("flag","mapq"))
  coverage <- vapply(exon,read1_count,0)
  if (!sum(coverage[-1])) stop("No Bap1 flank reads for ",bam)
  cat(lib$track[i],sum(n),"sampled templates and",length(total),"read-one lengths\n")
  list(count=n,lengths=by_window,statistics=data.frame(bam=basename(bam),n=length(total),
       mean_frag=mean(total),median_frag=median(total)),
       bap1=data.frame(bam=basename(bam),core=coverage[1],flank=sum(coverage[-1])))
}

# 3. The original three shards interleaved libraries in lexical order.
# Retain the sorted order at the merge. Only disjoint library IDs
# are read in parallel. All four comparisons use the same column order.
one <- measure_bam(ids[1])
rest <- parallel::mclapply(ids[-1],measure_bam,mc.cores=workers)
stopifnot(all(vapply(rest,is.list,TRUE)))
by_file <- c(list(one),rest)
observed <- do.call(cbind,lapply(by_file,function(x) x$count))
colnames(observed) <- basename(lib$bam[ids])
stopifnot(nrow(observed)==nrow(queries),ncol(observed)==30L)
print(observed[1:4,1:3])
saveRDS(list(region=queries,counts=observed),file.path(run_tables,"sampled_counts.rds"))
length_obs <- data.table::rbindlist(base::lapply(by_file,function(x) x$lengths))
length_stats <- data.table::rbindlist(base::lapply(by_file,function(x) x$statistics))
read_counts <- data.table::rbindlist(base::lapply(by_file,function(x) x$bap1))
write_precise(length_obs,file.path(run_tables,"length_observations.tsv.gz"))
write_precise(length_stats,file.path(run_tables,"fragment_lengths.tsv"))
write_precise(read_counts,file.path(run_tables,"bap1_first_reads.tsv"))
cat("Saved",length(observed),"independent overlap counts in",run_tables,"\n")
