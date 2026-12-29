# 65_histones/01_runs/section_65a7_join_measurements.R
# Which measured summit intervals survive the original DiffBind filter?
# Unit    One region, before and after applying a maximum-library RPKM filter of one.
# Inputs  65a initial object, 65a2 per-read peak counts, 65a3 summit windows and 65a5 paired counts.
# Outputs 65_histones/01_runs/early_ub/summit.rds and summit_filter.tsv.gz.
# From research/R in diffbind run   Rscript 65_histones/01_runs/section_65a7_join_measurements.R

suppressPackageStartupMessages({library(DiffBind);library(BiocParallel)})
source("shared/precision.R")
source("64_atac/peak_intervals.R")
folder <- "65_histones/01_runs/early_ub"
out <- Sys.getenv("HISTONE_STAGE_OUTPUT",folder)
dir.create(out,showWarnings=FALSE,recursive=TRUE)
samples <- read.delim(file.path(folder,"samples.tsv"))
initial <- readRDS(file.path(folder,"initial.rds"))
windows <- read.delim(file.path(folder,"summit_windows.tsv.gz"))
ids <- samples$SampleID
register(SerialParam())
data.table::setDTthreads(1L)
stopifnot(packageVersion("DiffBind")=="3.16.0")

# 1. Reconstruct the paired-read filter in R. The closed width
# includes both ends of a 401 bp summit window. A high maximum in
# one library suffices to retain an interval in the combined test.
pairs <- lapply(file.path(folder,"window_pairs",paste0(ids,".rds")),readRDS)
stopifnot(identical(vapply(pairs,"[[","","sample"),ids))
for (i in seq_along(ids)) stopifnot(identical(bed_key(pairs[[i]]$intervals),bed_key(windows)))
M <- do.call(cbind,lapply(pairs,function(d) as.numeric(d$reads$counts)))
colnames(M) <- ids
size <- vapply(pairs,function(d) d$reads$libsize,0)
rpkm <- sweep(M/(windows$width/1000),2L,size/1e6,"/")
maximum <- apply(rpkm,1L,max)
include <- maximum>=1
print(table(include))
write_precise(data.frame(windows,max_rpkm=maximum,include),file.path(out,"summit_filter.tsv.gz"))

# 2. Run the 3.16.0 counting procedure on the actual per-library
# measurements. The two private function copies only change how
# the measured vectors enter the package. Its summit, support and
# count filters are left intact. Neither loaded namespace is edited.
# Stop at the first base or sample disagreement before using counts.
recover <- function(countrec,intervals,bWithoutDupes=FALSE,bLowMem=FALSE,
         yieldSize,mode,singleEnd,scanbamparam,fileType=0,summits,fragments,
         minMappingQuality=0,minCount=0,interfeature=TRUE) {
  index <- match(countrec$bamfile,samples$bamReads)
  stopifnot(!is.na(index),!bWithoutDupes,minMappingQuality==15L,minCount==0,
            identical(mode,"IntersectionNotEmpty"),interfeature,countrec$insert==125)
  sample <- ids[index]
  stage <- if (bLowMem) "window_pairs" else "unfiltered"
  observed <- readRDS(file.path(folder,stage,paste0(sample,".rds")))
  stopifnot(identical(observed$sample,sample))
  target <- setNames(as.data.frame(intervals[,1:3]),bed_fields)
  if (!identical(bed_key(observed$intervals),bed_key(target))) {
    i <- which(bed_key(observed$intervals)!=bed_key(target))[1]
    print(observed$intervals[i,])
    print(target[i,])
    stop("Different query at ",sample," in ",stage)
  }
  cat(stage,sample,nrow(target),"matching intervals\n")
  observed$reads
}
local_count <- new.env(parent=asNamespace("DiffBind"))
local_count$pv.do_getCounts <- recover
local_count$pv.counts <- get("pv.counts",envir=asNamespace("DiffBind"))
local_count$dba.count <- DiffBind::dba.count
environment(local_count$pv.counts) <- local_count
environment(local_count$dba.count) <- local_count
summit <- local_count$dba.count(initial,summits=200,filter=1,minOverlap=2,
                       bRemoveDuplicates=FALSE,bParallel=FALSE)
summit$config$RunParallel <- FALSE
print(dba.show(summit))

# 3. Check the R and package filter decisions for each location.
# This object now supplies the summit pass of 65b.
retained <- summit$peaks[[1L]][,1:3]
names(retained) <- bed_fields
stopifnot(identical(bed_key(retained),bed_key(windows[include,])))
saveRDS(summit,file.path(out,"summit.rds"))
cat("Saved paired counts and eligibility decisions in",out,"\n")
