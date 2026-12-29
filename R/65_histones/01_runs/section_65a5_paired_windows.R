# 65_histones/01_runs/section_65a5_paired_windows.R
# How many high-quality read pairs overlap each recentered window?
# Unit    One read pair assigned to a single eligible P12 H2AK119ub window.
# Inputs  65a3 weighted windows and the eight indexed 65a BAMs.
# Outputs 65_histones/01_runs/early_ub/window_pairs/<sample>.rds.
# From research/R in diffbind run   Rscript 65_histones/01_runs/section_65a5_paired_windows.R

suppressPackageStartupMessages({library(DiffBind);library(BiocParallel)})
register(SerialParam())
folder <- "65_histones/01_runs/early_ub"
out <- file.path(folder,"window_pairs")
dir.create(out,showWarnings=FALSE)
samples <- read.delim(file.path(folder,"samples.tsv"))
windows <- read.delim(file.path(folder,"summit_windows.tsv.gz"))
selected <- Sys.getenv("HISTONE_LIBRARY","")
if (nzchar(selected)) {
  ids <- strsplit(selected,",",fixed=TRUE)[[1]]
  stopifnot(all(ids %in% samples$SampleID))
  samples <- samples[match(ids,samples$SampleID),]
}
intervals <- windows[c("chr","start","end")]
print(head(intervals))
stopifnot(all(windows$width==windows$end-windows$start+1L))

# 1. The weighted summit calculation used single extended reads.
# At this second pass DiffBind calls GenomicAlignments on paired
# reads. Remove bases shared with other windows and accept only
# pairs assigned to exactly one window. Section 65a6 implements
# this assignment independently and compares the full peak pass.
# Keep each sample separately. The block size changes only memory.
for (i in seq_len(nrow(samples))) {
  id <- samples$SampleID[i]
  file <- samples$bamReads[i]
  cat(format(Sys.time(),tz="UTC"),"counting",id,"in recentered windows\n")
  x <- DiffBind:::pv.getCountsLowMem(bamfile=file,intervals=intervals,
       bWithoutDups=FALSE,mode="IntersectionNotEmpty",yieldSize=500000L,
       singleEnd=FALSE,fragments=FALSE,params=NULL,minCount=0L,minQC=15L,interfeature=TRUE)
  stopifnot(length(x$counts)==nrow(intervals))
  print(c(pairs=x$libsize,in_windows=sum(x$counts)))
  saveRDS(list(sample=id,intervals=intervals,reads=x),file.path(out,paste0(id,".rds")))
}
cat("Saved library-specific paired counts in",out,"\n")
