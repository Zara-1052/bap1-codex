# 69_granule_dna/archive_mapping.R
# Process only a complete local archive or an identified stream of
# retained pairs. File order is spot order within each chromosome.
source("69_strand_index/local_archives.R")
source("69_granule_dna/paired_windows.R")
source("69_granule_dna/read_blocks.R")

map_granule_range <- function(stream,first,last,output,genome,index,chunk=65536L) {
  if (!dir.create(output,recursive=TRUE,showWarnings=FALSE)) stop("Existing range at ",output)
  event_paths <- file.path(output,paste0("chr",1:19,".ev"))
  for (p in event_paths) writeBin(raw(),p)
  sample_path <- file.path(output,"probe.tab")
  calls_path <- file.path(output,"crosscheck.tsv")
  writeBin(raw(),sample_path)
  writeBin(raw(),calls_path)
  summary <- list()
  for (i in seq.int(first,last,by=chunk)) {
    n <- min(last-i+1L,chunk)
    rows <- readLines(stream,n=n,warn=FALSE)
    if (length(rows)!=n) stop("Incomplete range at spot ",i)
    reads <- decode_spots(rows,151L,i)
    mapped <- granule_pairs(reads,genome,index,q_min=20L)
    # The raw crosscheck includes candidate events later rejected as
    # contradictory. Only the first 16,384 pairs of the lane are saved.
    if (i<=16384L) {
      write(rows[reads$spot<=16384L],sample_path,ncolumns=1L,append=TRUE)
      x <- mapped$calls[mapped$calls$spot<=16384L,]
      write.table(x,calls_path,append=TRUE,sep="\t",quote=FALSE,row.names=FALSE,col.names=FALSE)
    }
    for (chr in unique(mapped$events$chr)) {
      use <- mapped$events[mapped$events$chr==chr,]
      dest <- file(event_paths[chr],"ab")
      tryCatch(writeBin(pack_granule(use),dest),finally=close(dest))
    }
    summary[[length(summary)+1L]] <- mapped$qc
  }
  if (length(readLines(stream,n=1L))) stop("Extra records after spot ",last)
  # Pairs, overlaps and conflicts are repeated for all eight diagnostics.
  # Sum chunks at the same mate and window, then read one total per range.
  totals <- summary[[1]]
  values <- setdiff(names(totals),c("mate","block"))
  totals[values] <- Reduce("+",lapply(summary,function(row) row[values]))
  stopifnot(all(totals$pairs==last-first+1),all(totals$events==sum(file.size(event_paths))/8))
  write.table(totals,file.path(output,"qc.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
  totals
}
