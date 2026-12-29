# 29_parmar_method/section_29pm04_fragment_midpoints.R
# Do independent paired reads support the same regional direction?
# Unit    one unique MAPQ 30 or higher autosomal fragment midpoint in a BED interval
# Inputs  29pm01, original retained public fragment Parquets and 24c2 totals
# Outputs raw autosomal counts, counts per million denominators and duplicate exclusions
# From research/R in mariner_env run
# Rscript 29_parmar_method/section_29pm04_fragment_midpoints.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_parmar_method/tables"
source("shared/formats.R")
folder <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/fragments")
libraries <- fread(file.path(out,"libraries.tsv"))
regions <- fread(file.path(out,"regions.tsv.gz"))[location=="autosome"]
depth <- fread("24_scale/tables/trace/library_stats.tsv")
min_mapq <- 30L

# 29pm04.1  Count a fragment once in every region containing its center ----
# Midpoints use the base just right of center when the span is even.
# Ends are excluded and starts included. Overlapping intervals can
# both count a fragment. This counts points, unlike 24c coverage.
count_midpoints <- function(midpoints,starts,ends) {
  sorted <- sort.int(midpoints,method="radix")
  findInterval(ends,sorted,left.open=TRUE)-findInterval(starts,sorted,left.open=TRUE)
}

# 29pm04.2  Collapse duplicates within a chromosome after the MAPQ filter ----
counts <- matrix(0L,nrow(regions),nrow(libraries),dimnames=list(NULL,libraries$lib))
record_counts <- list()
for (i in seq_len(nrow(libraries))) {
  sample <- libraries[i]
  fragments <- as.data.table(read_parquet(file.path(folder,paste0(sample$srr,".parquet")),
                   c("ch","left","span","mapq")))
  n_high <- sum(fragments$mapq>=min_mapq)
  high <- fragments[mapq>=min_mapq & ch %in% 1:19,.(ch,left,span)]
  unique_high <- unique(high)
  unique_high[,mid:=left+span%/%2L]
  stopifnot(all(unique_high$span>0L),nrow(unique_high)==depth[srr==sample$srr,n_unique])
  rows <- split(seq_len(nrow(unique_high)),unique_high$ch)
  for (j in 1:19) {
    query <- which(regions$chrom==paste0("chr",j))
    midpoints <- unique_high$mid[rows[[as.character(j)]]]
    counts[query,i] <- count_midpoints(midpoints,regions$start[query],regions$end[query])
    if (j==1L && i==1L) {
      peak <- regions[query[1L]]
      contributing <- unique_high[ch==1L & mid>=peak$start & mid<peak$end]
      print(peak)
      print(head(contributing))
      stopifnot(nrow(contributing)==counts[query[1L],i])
      write_precise(contributing,file.path(out,"example_fragments.tsv"))
    }
  }
  record_counts[[i]] <- data.table(lib=sample$lib,srr=sample$srr,n_q30_all_chrom=n_high,
     n_q30_chr1_19=nrow(high),n_unique_q30_chr1_19=nrow(unique_high))
  print(record_counts[[i]])
  rm(fragments,high,unique_high,rows)
  gc()
}

# 29pm04.3  Retain the zero rows until the model step ----
totals <- rbindlist(record_counts)
write_precise(totals,file.path(out,"fragment_totals.tsv"))
for (panel in unique(regions$set)) {
  i <- which(regions$set==panel)
  d <- cbind(regions[i,.(chrom,start,end)],as.data.table(counts[i,]))
  cat(panel,nrow(d),"autosomal records and",sum(rowSums(counts[i,])==0),"entirely empty\n")
  write_precise(d,file.path(out,paste0(panel,"_fragment_counts.tsv.gz")))
}
cat("Saved midpoint counts and library denominators in",out,"\n")
