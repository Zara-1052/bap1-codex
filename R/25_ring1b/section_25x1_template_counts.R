# 25_ring1b/section_25x1_template_counts.R
# Does duplicate collapse change the number of RING1B fragments at each peak?
# Unit    One proper autosomal fragment or distinct pair of endpoints.
# Inputs  20b BAP1_PAIR_DIR, 25w1 peak coordinates and library key.
# Outputs 25_ring1b/tables/templates/ full counts, depth and Bap1 window counts.
# From research/R in mariner_env run
# Rscript 25_ring1b/section_25x1_template_counts.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("shared/formats.R")
source("25_ring1b/ring_windows.R")
out <- "25_ring1b/tables"
destination <- file.path(out,"templates")
dir.create(destination,recursive=TRUE,showWarnings=FALSE)
pairs <- Sys.getenv("BAP1_PAIR_DIR",file.path(Sys.getenv("TMPDIR",tempdir()),"bap1_pairs"))
libraries <- fread(file.path(out,"libraries.tsv"))
peaks <- peak_locations(out)
peaks[,ch:=match(seqnames,paste0("chr",1:19))]
print(peaks[is.na(ch),.N,by=seqnames])

# 25x1.1  Trace the first candidate control before filtering ----
# The laboratory count includes other contigs. The earlier paired
# table contains autosomes only. Leave the corresponding peak rows
# visible with structural zeros in this reconstruction.
first_pair <- file.path(pairs,paste0(libraries$sample[1],".parquet"))
fields <- c("ch","left","span","mapq")
first_group <- as.data.table(read_parquet(first_pair,fields,0L))
print(head(first_group))
print(first_group[,.(rows=.N,at_q15=sum(mapq>=15),at_q30=sum(mapq>=30))])

# 25x1.2  Preserve both old and chromosome-wide duplicate definitions ----
# The archived code deduplicated peak counts within each Parquet row
# group, but deduplicated library totals across the whole chromosome.
# Adjacent groups can share one or more endpoints. Since the fragments
# are sorted by chromosome, left and span, only their boundary key can
# be repeated. Keep these keys for an explicit correction.
one_library <- function(id,sample) {
  path <- file.path(pairs,paste0(sample,".parquet"))
  file <- reticulate::import("pyarrow.parquet",convert=FALSE)$ParquetFile(path)
  groups <- reticulate::py_to_r(file$num_row_groups)
  file$close()
  all_counts <- within_group <- corrected <- integer(nrow(peaks))
  total <- distinct <- 0
  last <- NULL
  boundary <- core <- list()
  for (i in seq_len(groups)) {
    block <- as.data.table(read_parquet(path,fields,i-1L))
    block <- block[mapq>=15L]
    core[[i]] <- block[ch==14L & mapq>=30L & left>31150000L & left<31350000L]
    total <- total+nrow(block)
    block[,duplicate:=duplicated(block,by=c("ch","left","span"))]
    block[,crosses:=FALSE]
    if (!is.null(last)) {
      repeated <- block$ch[1]==last$ch && block$left[1]==last$left && block$span[1]==last$span
      if (repeated) {
        block[1,crosses:=TRUE]
        boundary[[i]] <- data.table(id=id,group=i,ch=last$ch,left=last$left,span=last$span)
      }
    }
    distinct <- distinct+sum(!block$duplicate & !block$crosses)
    last <- block[.N]
    for (chrom in unique(block$ch)) {
      where <- which(peaks$ch==chrom)
      here <- peaks[where]
      fragments <- block[ch==chrom]
      all_counts[where] <- all_counts[where]+peak_totals(fragments,here)
      within_group[where] <- within_group[where]+peak_totals(fragments[duplicate==FALSE],here)
      corrected[where] <- corrected[where]+peak_totals(fragments[!duplicate & !crosses],here)
    }
  }
  values <- data.table(peak=peaks$peak,withdup=all_counts,dedup=within_group,whole=corrected)
  depth <- data.table(library=id,frag_all_q15=total,frag_dedup_q15=distinct,
                      dup_fraction=1-distinct/total)
  local <- rbindlist(core)
  local_counts <- cbind(data.table(library=sample),as.data.table(as.list(core_counts(local))))
  stopifnot(all(corrected<=within_group),all(within_group<=all_counts))
  cat(sprintf("%s  %d eligible  %d unique  %d corrected peaks\n",
              id,total,distinct,sum(within_group!=corrected)))
  print(local_counts)
  list(counts=values,depth=depth,core=local_counts,fragments=local,boundary=rbindlist(boundary))
}

# 25x1.3  Read one library at a time and retain the region-level data ----
selected <- strsplit(Sys.getenv("BAP1_RING_IDS",paste(libraries$id,collapse=",")),",",fixed=TRUE)[[1]]
stopifnot(length(selected)>0L,all(selected %in% libraries$id))
for (who in selected) {
  library_result <- one_library(who,libraries[id==who,sample])
  saveRDS(library_result,file.path(destination,paste0(who,".rds")))
}
cat("Saved counts for",paste(selected,collapse=", "),"in",destination,"\n")
