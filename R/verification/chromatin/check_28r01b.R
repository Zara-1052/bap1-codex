source("verification/chromatin/compare_tables.R")
out <- "28_redteam/tables"
source_dir <- "../reviews/opus_redteam"
reference <- file.path(source_dir,"results")
read_result <- function(folder,name) fread(file.path(folder,name),sep="\t",na.strings=c("NA",""),integer64="double")
fresh <- function(name) read_result(out,name)
archived <- function(name) read_result(reference,name)
# Use original-format HDF5 grids from replay_24_28_grids.py, the
# R 02b grids and the historical label archive. Reassign each bin
# by binary search in two sorted endpoint vectors per BED.
source("shared/measurements.R")
source("22_ubiquitin/bin_annotations.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
retained <- Sys.getenv("BAP1_SOURCE_BINS")
if(!nzchar(retained)) stop("See verification/chromatin/restored_grids/README.md")
new_bins <- Sys.getenv("BAP1_BINS","02_chromatin_signals/bins")
stopifnot(normalizePath(retained)!=normalizePath(new_bins))
tracks <- read_result("24_scale/tables/trace","version_hashes.tsv")
up <- read_bed(file.path(Sys.getenv("BAP1_REPOS","/data2/codex/repos"),
                         "early-modality/data/PI/adult/K119ub_fullpeak_up.bed"))
manual <- fread(file.path(Sys.getenv("BAP1_REPOS","/data2/codex/repos"),
                      "mariner_hi-c/lab/pipeline-scripts/media_normalization/manual.mask.ultimate.bed"),
                header=FALSE,select=1:3,col.names=c("chrom","start","end"))
archive <- file.path(work,"retained/opus/ub_composition/labels_50bp.npz")
pieces <- list()
for (chr in mouse_autosomes) {
  lab <- read_npz(archive,paste0("lab_",chr))[[1L]]
  updated <- readRDS(file.path("22_ubiquitin/tables/labels",paste0(chr,".rds")))$lab
  n <- length(lab)
  zero <- seq_len(n)-1L
  at_peak <- up[chrom==chr]
  starts <- pmax(0L,(at_peak$start-1000L)%/%50L)
  ends <- (at_peak$end+1000L)%/%50L
  gain <- findInterval(zero,sort(starts))>findInterval(zero,sort(ends+1L))
  mask <- manual[chrom==chr]
  hidden <- findInterval(zero,sort(mask$start%/%50L))>findInterval(zero,sort(mask$end%/%50L+1L))
  fresh_up <- overlap_bins(at_peak[,.(start=pmax(0L,start-1000L),end=end+1001L)],n)
  fresh_mask <- overlap_bins(mask[,.(start,end=end+1L)],n)
  stopifnot(all(lab==updated),identical(gain,fresh_up),identical(hidden,fresh_mask))
  union <- logical(n)
  for (track in tracks$track) {
    x <- read_track(chr,track,retained)
    y <- read_track(chr,track,new_bins)
    if (!all(x==y)) stop("Signal differs for ",chr," ",track," ",which(x!=y)[1L])
    union <- union | x>0
  }
  valid <- union & lab<7L
  pieces[[chr]] <- data.table(chrom=chr,n=n,valid=sum(valid),
       lab_autosomes=sum(union & !hidden),quiet=sum(valid & lab<=1L),
       quiet_outside_up=sum(valid & lab<=1L & !gain),outside_up=sum(valid & !gain),
       outside_up_and_active=sum(valid & !gain & !lab %in% c(2L,4L)))
  print(pieces[[chr]])
}
numbers <- rbindlist(pieces)
fwrite(numbers,"verification/chromatin/fields/28r01b_support.tsv",sep="\t")
print(numbers[,lapply(.SD,sum),.SDcols=-"chrom"])
support <- fresh("percentile_support.tsv")
extra <- fresh("quiet_p99.tsv")
for (field in c("outside_up","outside_up_and_active","quiet")) {
  stopifnot(all(sum(numbers[[field]])==support[[field]]))
}
stopifnot(all(sum(numbers$valid)==support$all),
          all(sum(numbers$quiet_outside_up)==extra[set=="quiet_outside_up",n]),
          all(sum(numbers$lab_autosomes)==extra[set=="lab_without_X",n]))
cat("All 12 replayed and R-derived autosomal tracks and bin decisions agree exactly.\n")
