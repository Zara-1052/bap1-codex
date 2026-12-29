# 65_histones/03_adult/section_65n7_summit_labels.R
# Does restoring tied maximum coordinates move the one-base summit?
# Unit    One peak, before and after blacklist subtraction, in a developmental control
# Inputs  65n5 parent and surviving rows, 65n6 original and restored field 6, same bedGraphs
# Outputs 65_histones/03_adult/tables/developmental/{tied_summits,shift_summary}.tsv
# From research/R on EC2 in mariner_env run
# Rscript 65_histones/03_adult/section_65n7_summit_labels.R

suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
out <- "65_histones/03_adult/tables/developmental"
directory <- file.path(Sys.getenv("LAB_1","/data/rs_256"),"workdir/seacr.aug12.all.frag")
peaks <- fread(file.path(out,"high_regions.tsv.gz"))
# get_summits_seacr.py used the start itself for a missing end. For a
# complete field, printing the nonnegative midpoint as an integer floors it.
peaks[, before := ifelse(endsWith(original,"-"),rs,floor((rs+re)/2))]
peaks[, after := floor((rs+re)/2)]
peaks[, shift_bp := after-before]
stopifnot(all(peaks$shift_bp >= 0),all((peaks$shift_bp > 0) == (peaks$ties > 1L)))
print(peaks[shift_bp > 0][1])

# 1. A midpoint spanning two distinct maxima can fall in a trough. Check
# the actual integer height at that base, leaving a gap at zero rather
# than assigning it the height of an earlier run.
support <- function(id) {
  changes <- peaks[library == id & shift_bp > 0]
  file <- file.path(directory,paste0(id,"_aligned_reads_treat_integer.bdg"))
  graph <- fread(file,header = FALSE,col.names = c("chrom","start","end","height"))
  chromosomes <- unique(graph$chrom)
  stride <- 2^29
  grid <- match(graph$chrom,chromosomes)*stride+graph$start
  stopifnot(!is.unsorted(grid),max(graph$end) < stride)
  height_at <- function(position) {
    i <- findInterval(match(changes$chrom,chromosomes)*stride+position,grid)
    stopifnot(all(i > 0))
    present <- graph$chrom[i] == changes$chrom & position < graph$end[i]
    ifelse(present,graph$height[i],0L)
  }
  changes[, original_height := height_at(before)]
  changes[, restored_height := height_at(after)]
  changes[, last_height := height_at(re-1L)]
  stopifnot(all(changes$original_height == changes$height),all(changes$last_height == changes$height))

  # 2. The downstream BED subtraction copies the signal annotation to
  # surviving pieces. Join on the complete parent coordinates. A split
  # can have more than one surviving record with the same height label.
  parents <- fread(file.path(out,paste0(id,"_parents.tsv.gz")))
  keep <- fread(file.path(out,paste0(id,"_pieces.tsv.gz")))
  k <- c("chrom","start","end")
  stopifnot(!anyDuplicated(parents[,..k]))
  changes <- merge(changes,parents[,.(chrom,start,end,line,pieces,masked)],by = k,sort = FALSE)
  stopifnot(nrow(changes) == sum(peaks$library == id & peaks$ties > 1L))
  changes[, surviving_label_copies := tabulate(match(keep$line,line),nbins = .N)]
  stopifnot(all(changes$pieces == changes$surviving_label_copies))
  cat(id,nrow(changes),"moved summits,",sum(changes$restored_height == 0L),"in an uncovered gap.\n")
  changes
}
changes <- rbindlist(lapply(unique(peaks$library),support))
summary <- changes[,.(shifted = .N,median_bp = median(shift_bp),maximum_bp = max(shift_bp),
  originals_at_max = sum(original_height == height),restored_at_max = sum(restored_height == height),
  restored_zero = sum(restored_height == 0L),surviving_parents = sum(pieces > 0L),
  surviving_pieces = sum(pieces)),by = library]
print(summary)
fwrite(changes,file.path(out,"tied_summits.tsv"),sep = "\t")
fwrite(summary,file.path(out,"shift_summary.tsv"),sep = "\t")
cat("Saved changed locations and summary to",out,"\n")
