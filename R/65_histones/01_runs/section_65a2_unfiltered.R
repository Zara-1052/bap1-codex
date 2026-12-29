# 65_histones/01_runs/section_65a2_unfiltered.R
# Which full peaks can contribute to summit calling before low signal is filtered?
# Unit    Every initial P12 H2AK119ub consensus by library, including subsequently excluded peaks.
# Inputs  65a initial.rds and the same eight indexed BAMs.
# Outputs 65_histones/01_runs/early_ub/unfiltered/<sample>.rds.
# From research/R in diffbind run   Rscript 65_histones/01_runs/section_65a2_unfiltered.R

suppressPackageStartupMessages(library(DiffBind))
folder <- "65_histones/01_runs/early_ub"
out <- file.path(folder,"unfiltered")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
samples <- read.delim(file.path(folder,"samples.tsv"))
initial <- readRDS(file.path(folder,"initial.rds"))
selected <- Sys.getenv("HISTONE_LIBRARY","")
width <- 125L
minimum <- 15L

# 1. Read the numeric endpoints of the internal consensus exactly
# as used by the package. Keep the chromosome dictionary explicit.
x <- initial$binding
intervals <- data.frame(chr=initial$chrmap[x[,1L]],start=x[,2L],end=x[,3L])
stopifnot(identical(colnames(x)[-(1:3)],samples$SampleID),!anyNA(intervals))
print(head(intervals))
if (nzchar(selected)) {
  ids <- strsplit(selected,",",fixed=TRUE)[[1L]]
  stopifnot(all(ids %in% samples$SampleID))
  samples <- samples[match(ids,samples$SampleID),]
}

# 2. Retain the package's per-library read count, summit position
# and height before any window can be removed. These native BAM
# measurements let us reconstruct the weighting in 65a3 and
# compare against the separate alignment rules in 65a4.
for (i in seq_len(nrow(samples))) {
  id <- samples$SampleID[i]
  path <- samples$bamReads[i]
  cat(format(Sys.time(),tz="UTC"),"reading",id,"from",path,"\n")
  measured <- DiffBind:::cpp_count_reads(bamfile=path,insertLength=width,
       fileType=DBA_READS_DEFAULT,bufferSize=1000000L,intervals=intervals,
       bWithoutDupes=FALSE,summits=0L,minMappingQual=minimum,minVal=0L)
  stopifnot(length(measured$counts)==nrow(intervals))
  print(c(mapped=measured$libsize,assignments=sum(measured$counts),
          positive_heights=sum(measured$heights>0)))
  saveRDS(list(sample=id,intervals=intervals,reads=measured),file.path(out,paste0(id,".rds")))
}
cat("Saved raw library measurements in",out,"\n")
