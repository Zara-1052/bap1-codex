# verification/chromatin/check_23co02_runs.R
# Run from research/R with Rscript verification/chromatin/check_23co02_runs.R
library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("verification/chromatin/coordinate_fields.R")
corrections <- "23_peak_coordinates/tables"
difference <- file.path(corrections,"differences")
evidence <- "verification/chromatin/fields"

# Follow all registered preparations through two independent count
# partitions after conversion. Require exact per-unit counts, including
# the zero cells and both P12 versions. No floating tolerance applies.
b <- file.path(corrections,"23_active_domains/runs")
assigned <- "92_provenance/tables/overlay"
segments <- readRDS(file.path(assigned,"segments.rds"))
units <- readRDS(file.path(b,"units.rds"))
runs <- units[kind=="active_run"]
pooled <- units[kind=="cell"]
index <- integer(nrow(segments))
stopifnot(!anyDuplicated(pooled,by=c("lab","ovl")),all(segments$seg==seq_len(nrow(segments))-1L),
          all(units$unit==seq_len(nrow(units))-1L))
# Within active regions each segment must lie entirely inside one run.
# A lookup by start and validation by end is independent of the original
# per-bin code in 23f. Other cells are pooled across chromosomes.
for (j in 1:19) {
  chr <- paste0("chr",j)
  use <- which(segments$lab==4L & segments$chrom==chr)
  r <- runs[chrom==j]
  k <- findInterval(segments$b0[use],r$b0)
  stopifnot(all(k>0L),all(r$b1[k]>=segments$b1[use]),all(r$ovl[k]==segments$ovl[use]))
  index[use] <- r$unit[k]+1L
}
other <- which(segments$lab!=4L)
index[other] <- pooled[segments[other],on=.(lab,ovl),unit]+1L
stopifnot(!anyNA(index),all(index>=1L),max(index)<=nrow(units))
group_sums <- function(x) {
  totals <- rowsum(x,index,reorder=FALSE)
  sums <- numeric(nrow(units))
  sums[as.integer(rownames(totals))] <- totals[,1L]
  sums
}
stopifnot(all(group_sums(segments$n_bins)==units$n_bins))
samples <- fread(file.path(b,"libraries.tsv"))
report <- list()
for (id in samples$library) {
  file <- paste0(id,".rds")
  direct <- readRDS(file.path(b,"counts",file))
  for (release in names(direct)) {
    if (release=="full") count <- readRDS(file.path(assigned,"counts",file))$segment_counts else
      count <- readRDS(file.path(assigned,"historical/segments",file))
    segment_total <- group_sums(count)
    residual <- direct[[release]]$counts-segment_total
    if (any(residual!=0L)) {
      print(units[which(residual!=0L)[1]])
      stop("Direct unit count differs from the segment total in ",id," ",release)
    }
    report[[paste(id,release)]] <- data.table(library=id,release,units=nrow(units),
       readable=sum(count),changed=sum(residual!=0),largest=max(abs(residual)))
  }
}
receipt <- rbindlist(report)
print(receipt[,.(libraries=.N,cells=sum(units),counts=sum(readable),differences=sum(changed)),by=release])
write_precise(receipt,file.path(evidence,"23co_run_counts.tsv"))
cat("All longer-run counts verified through the independent 92o3b assignment.\n")
