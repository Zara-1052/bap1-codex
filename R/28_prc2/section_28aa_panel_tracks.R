# 28_prc2/section_28aa_panel_tracks.R
# Was the antibody signal concentrated in the expected chromatin
# domains before a comparison of genotypes was attempted?
# Unit: one readable 50 bp segment run in a CUT&RUN library.
# Inputs: 22a segment IDs, 16 May base tracks and three August
# RING1B controls measured with the same coverage pipeline.
# Outputs: tables/libraries.tsv, per-segment unrounded coverage under
# tables/area/ and the total readable signal for each library.
# Working directory: research/R
# Rscript 28_prc2/section_28aa_panel_tracks.R

# With BAP1_PEAK_START=workbook, read the inclusive full peaks and
# keep the alternative results separately under 23_peak_coordinates.
source("23_peak_coordinates/full_peak_definition.R")
library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("22_ubiquitin/bin_annotations.R")
folder <- file.path(Sys.getenv("BAP1_MEDIA","/media/rs_256"),"normalization")
panels <- overlay_root
out <- peak_result_dir("28_prc2","tables")
dir.create(file.path(out,"area"),showWarnings=FALSE,recursive=TRUE)
workers <- as.integer(Sys.getenv("BAP1_PRC_WORKERS","1"))
marks <- c("EZH2","SUZ12","JARID2","RING1B")
segments <- as.data.table(readRDS(file.path(panels,"segments.rds")))
stopifnot(identical(segments$seg,seq_len(nrow(segments))-1L))

# 28aa.1  The May panel has four consecutive indices per antibody ----
# Control and mutant alternate. Numbered labels may identify animals
# shared between antibodies. A corresponding sample sheet is absent.
panel <- data.table(index=29:44,antibody=rep(marks,each=4L),genotype=rep(c("ctrl","mut"),8L),
                    number=rep(c(1L,1L,2L,2L),4L))
panel[,animal:=paste0(genotype,number)]
panel[,library:=paste(antibody,animal,sep="_")]
panel[,file:=file.path(folder,sprintf("sorted_260522_index_%d_Bap1Math1_adult_%s_%d_%s_S%d_L001_aligned_reads.bam_norm.bw",
         index,genotype,number,antibody,index+42L))]
panel[,preparation:="260522"]
positive <- data.table(index=c(1L,3L,5L),antibody="POS_RING1B_260810",genotype="ctrl",number=1:3,
                       preparation="260810")
positive[,animal:=paste0("idx",index)]
positive[,library:=paste0("POS_RING1B_260810_ctrl_",animal)]
positive[,file:=file.path(folder,sprintf("sorted_260810_index_%d_Bap1Math1_adult_ctrl_RING1B_S%d_aligned_reads.bam_norm.bw",
                                       index,index+8L))]
libraries <- rbind(panel,positive,use.names=TRUE)
if (any(!file.exists(libraries$file))) {
  print(libraries[!file.exists(file)])
  stop("Missing a panel track")
}
print(libraries[,.(index,library,animal,preparation)])
write_precise(libraries,file.path(out,"libraries.tsv"))

# 28aa.2  Integrate a base-resolution track across the 22a labels ----
# The input is per-library coverage, including duplicated fragments.
# Weight each run by its true length of overlap with the 50 bp bin.
# BED coordinates are zero-based. IRanges endpoints are one-based.
area_by_segment <- function(file,chr,segment) {
  bw <- rtracklayer::BigWigFile(file)
  length_bp <- GenomeInfoDb::seqlengths(bw)[chr]
  region <- GenomicRanges::GRanges(chr,IRanges::IRanges(1L,length_bp))
  x <- rtracklayer::import.bw(bw,which=region)
  keep <- which(x$score!=0)
  if (!length(keep)) stop("No positive signal on ",chr," in ",file)
  start <- IRanges::start(x)[keep]-1L
  end <- IRanges::end(x)[keep]
  first <- start%/%50L
  width <- (end-1L)%/%50L+1L-first
  bin <- rep(first,width)+sequence(width)-1L
  left <- pmax(bin*50L,rep(start,width))
  right <- pmin((bin+1L)*50L,rep(end,width))
  value <- rep(x$score[keep],width)*(right-left)
  id <- segment[bin+1L]
  readable <- !is.na(id) & id>=0L
  totals <- rowsum(value[readable],id[readable],reorder=FALSE)
  list(ids=as.integer(rownames(totals)),area=totals[,1L],intervals=length(keep),
       total=sum(value),readable=sum(value[readable]))
}

# 28aa.3  Preserve zero-coverage segments in the same reference order ----
# The link from a bin to a segment is explicit. All other bins carry
# a negative ID and do not enter the readable denominator.
measure_library <- function(j) {
  row <- libraries[j]
  signal <- numeric(nrow(segments))
  coverage <- list()
  for (chr in mouse_autosomes) {
    label <- readRDS(file.path(panels,"labels",paste0(chr,".rds")))
    d <- area_by_segment(row$file,chr,label$segment)
    stopifnot(all(segments$chrom[d$ids+1L]==chr),all(is.finite(d$area)))
    signal[d$ids+1L] <- d$area
    coverage[[chr]] <- data.table(library=row$library,chrom=chr,intervals=d$intervals,
                  segments_touched=length(d$ids),all_bp_signal=d$total,readable_bp_signal=d$readable)
  }
  saved <- file.path(out,"area",paste0(row$library,".rds"))
  saveRDS(signal,saved)
  stopifnot(sum(signal)>0)
  cat(format(Sys.time()),row$library,"readable signal × bp",sum(signal),"\n")
  list(windows=rbindlist(coverage),totals=row[,.(library,file,readable_total=sum(signal),n_seg=length(signal))])
}
# For one library interactively use measure_library(1L).
results <- parallel::mclapply(seq_len(nrow(libraries)),measure_library,mc.cores=workers)
stopifnot(all(vapply(results,is.list,TRUE)))
write_precise(rbindlist(lapply(results,"[[","windows")),file.path(out,"by_chromosome.tsv"))
write_precise(rbindlist(lapply(results,"[[","totals")),file.path(out,"summary.tsv"))
cat("Saved",nrow(libraries),"complete segment vectors in",out,"\n")
