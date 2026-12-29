# 65_histones/01_runs/section_65f4_recovered_splits.R
# Does a grouping inferred from the public P12 H3K27me3 alignments agree with the stored count analysis?
# Unit    A matched summit with mean normalized signal of at least 10 in one count matrix.
# Inputs  65f completed read-one and all-mate counts and the May and August 65c reports.
# Outputs 65_histones/01_runs/partitions/{recovered_splits,recovered_sizes}.tsv,
#         recovered_measurements.rds and recovered_support.tsv.gz.
# From research/R run   Rscript 65_histones/01_runs/section_65f4_recovered_splits.R

source("shared/precision.R")
source("65_histones/01_runs/library_splits.R")
source("65_histones/01_runs/report_reader.R")
folder <- "65_histones/01_runs/partitions"
reports <- readRDS("65_histones/01_runs/tables/reports.rds")
ids <- read.delim(file.path(folder,"samples.tsv"))$id
releases <- c(may2025="p12_me3_early_2025-05",aug2025_CT="p12_me3_08052025_CT")
data.table::setDTthreads(1L)

# 1. The incomplete scripts normalized to equal totals within
# these windows. Save both counters, keeping this approximation
# separate from the stored, full-library normalized matrices.
raw <- list(first_end=read.delim(file.path(folder,"first_end.tsv.gz")),
            all_mates=read.delim(file.path(folder,"all_mates.tsv.gz")))
normalize <- function(d) {
  M <- as.matrix(d[ids])
  sizes <- colSums(M)
  stopifnot(all(sizes>0))
  sweep(M,2L,sizes,"/")*mean(sizes)
}
matrices <- lapply(raw,normalize)
saveRDS(matrices,file.path(folder,"recovered_measurements.rds"))
sizes <- do.call(rbind,lapply(names(raw),function(name) {
  d <- raw[[name]]
  data.frame(name,library=ids,assignments=colSums(d[ids]))
}))
write_precise(sizes,file.path(folder,"recovered_sizes.tsv"))

# 2. Retain all comparison keys, even where the mean-signal filter
# differs between count rules. All 35 unordered assignments compete.
summary <- evidence <- list()
for (source in names(raw)) for (name in names(releases)) {
  d <- raw[[source]]
  x <- reports[[releases[[name]]]]$data
  k <- interval_id(d$chrom,d$s0+1L,d$end)
  j <- match(k,x$coordinate)
  stopifnot(!anyDuplicated(k),!anyDuplicated(x$coordinate))
  count <- matrices[[source]]
  eligible <- !is.na(j) & rowMeans(count)>=10
  results <- split_four(count[eligible,,drop=FALSE],data.frame(r=x$Fold[j[eligible]]))
  rank <- rank_splits(results,name,sum(eligible))
  print(head(rank,5L))
  evidence[[paste(source,name)]] <- data.frame(source,run=name,peak=k,report_row=x$row[j],
                           mean=rowMeans(count),eligible)
  summary[[paste(source,name)]] <- data.frame(source,rank)
}
write_precise(do.call(rbind,evidence),file.path(folder,"recovered_support.tsv.gz"))
write_precise(do.call(rbind,summary),file.path(folder,"recovered_splits.tsv"))
cat("Saved the completed grouping checks for both abandoned measurements in",folder,"\n")
