# 65_methylation_panels/section_65p16_control_signal.R
# How much control H3K27me3 signal lies in each GST peak?
# Unit    One full-width GST interval or the same interval with 2 kb on each side.
# Inputs  65p05 tested peaks, merged control H3K27me3 and H2AK119ub BigWigs.
# Outputs 65_methylation_panels/tables/ control_measures.rds, track_inventory.tsv.
# From research/R on EC2 in mariner_env run
# Rscript 65_methylation_panels/section_65p16_control_signal.R

suppressPackageStartupMessages(library(IRanges))
source("65_methylation_panels/panel_inputs.R")
peaks <- read_panel_file("gst_states.rds")
tracks <- file.path(repos,"sdsc/bigwigs",c("H3K27me3Ctrl.bw","H2AK119ubCtrl.bw"))
names(tracks) <- c("k27me3","k119ub")
flank <- 2000L
stopifnot(all(file.exists(tracks)))

# 1. The decoder returns original BigWig runs. Intersect them with
# each zero-based half-open query and weight by the number of bases
# in common. Use covered bases as the denominator. A complete gap on
# a represented contig becomes zero. A missing contig stays unmeasured.
window_mean <- function(runs,start0,end0) {
  q <- IRanges(start0+1L,end0)
  r <- IRanges(runs$start+1L,runs$end)
  hits <- findOverlaps(q,r)
  i <- queryHits(hits)
  j <- subjectHits(hits)
  bp <- pmin(end0[i],runs$end[j])-pmax(start0[i],runs$start[j])
  stopifnot(all(bp>0))
  total <- numeric(length(q))
  covered <- integer(length(q))
  if (length(i)) {
    sums <- rowsum(cbind(area=bp*runs$value[j],bases=bp),i)
    id <- as.integer(rownames(sums))
    total[id] <- sums[,"area"]
    covered[id] <- sums[,"bases"]
  }
  stopifnot(all(covered<=width(q)))
  mean <- ifelse(covered>0,total/covered,0)
  data.frame(mean,covered,width=width(q))
}

# 2. Follow chromosome 1 through the calculation. The alternative
# interval adds 2 kb on both sides and clips to chromosome bounds.
measure_chromosome <- function(path,chrom,expanded=FALSE) {
  positions <- which(peaks$chr==chrom)
  intervals <- read_bigwig(path,chrom)
  size <- attr(intervals,"chrom_length")
  stopifnot(all(diff(intervals$start)>=0L),all(head(intervals$end,-1L)<=tail(intervals$start,-1L)))
  start0 <- peaks$start[positions]-1L
  end0 <- pmin(peaks$end[positions],size)
  core <- window_mean(intervals,start0,end0)
  if (expanded) {
    wider <- window_mean(intervals,pmax(0L,start0-flank),pmin(size,end0+flank))
    names(wider) <- paste0(names(wider),"_2kb")
    core <- cbind(core,wider)
  }
  data.frame(input_row=positions,core)
}
first <- measure_chromosome(tracks["k27me3"],"chr1",TRUE)
print(head(first))

# 3. Each track can cover a different set of chromosomes. Restore
# DiffBind row order explicitly for the rank-based decile analysis.
measures <- metadata <- list()
for (mark in names(tracks)) {
  path <- tracks[[mark]]
  decoder <- reticulate::import("pyBigWig",convert=FALSE)$open(path)
  available <- names(reticulate::py_to_r(decoder$chroms()))
  decoder$close()
  represented <- intersect(unique(peaks$chr),available)
  by_chr <- list()
  for (chrom in represented) {
    by_chr[[chrom]] <- if (chrom=="chr1" && mark=="k27me3") first else
         measure_chromosome(path,chrom,mark=="k27me3")
    cat(mark,chrom,nrow(by_chr[[chrom]]),"windows\n")
  }
  all <- do.call(rbind,by_chr)
  stopifnot(!anyDuplicated(all$input_row))
  idx <- match(peaks$input_row,all$input_row)
  measures[[mark]] <- all[idx,]
  metadata[[mark]] <- data.frame(mark,path,sha256=digest::digest(file=path,algo="sha256"),
     contigs=length(available),missing=sum(is.na(idx)),fully_measured=sum(all$covered==all$width),
     partial=sum(all$covered>0 & all$covered<all$width),gap=sum(all$covered==0))
}
info <- do.call(rbind,metadata)
print(info)
saveRDS(measures,file.path(panel_dir,"control_measures.rds"))
write_precise(info,file.path(panel_dir,"track_inventory.tsv"))
cat("Saved",length(measures),"sets of control measurements in",panel_dir,"\n")
