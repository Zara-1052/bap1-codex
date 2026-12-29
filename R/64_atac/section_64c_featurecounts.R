# 64_atac/section_64c_featurecounts.R
# How do overlapping alignments and counted pairs differ at the original full-peak positions?
# Unit    A primary alignment or primary pair assigned to each overlapping SAF interval.
# Inputs  64a coordinate-sorted realignments and 64b laboratory SAF.
# Outputs 64_atac/featurecounts/{fc_reads,fc_frags}.txt.gz and .summary, assignments.tsv.
#         Set ATAC_COORDINATES=bed for a second run under 64_atac/featurecounts_bed.
# From research/R in mariner_env run   Rscript 64_atac/section_64c_featurecounts.R

source("shared/precision.R")
samples <- read.delim("64_atac/tables/libraries.tsv")
saf <- "64_atac/tables/fullpeak.saf"
sites <- read.delim(saf)
tool <- Sys.getenv("ATAC_FEATURECOUNTS","/home/ubuntu/miniconda3/bin/featureCounts")
coordinates <- Sys.getenv("ATAC_COORDINATES","reported")
stopifnot(coordinates %in% c("reported","bed"))
where <- if (coordinates=="bed") "64_atac/featurecounts_bed" else "64_atac/featurecounts"
out <- Sys.getenv("ATAC_ASSIGNMENTS",where)
threads <- as.integer(Sys.getenv("ATAC_FC_THREADS","3"))
dir.create(out,recursive=TRUE,showWarnings=FALSE)
version <- system2(tool,"-v",stdout=TRUE,stderr=TRUE)
print(version)
if (!any(grepl("v2.0.1",version,fixed=TRUE))) stop("These -p settings require the original Subread 2.0.1")
data.table::setDTthreads(1L)

# 1. The historical SAF keeps the laboratory's numerical start.
# The BED comparison adds one before presenting it to the one-based
# SAF reader. All other fields and all samples stay fixed.
if (coordinates=="bed") {
  sites$Start <- sites$Start+1L
  saf <- file.path(out,"bed_fullpeak.saf")
  data.table::fwrite(sites,saf,sep="\t")
}

# A mapped
# template can span a peak without either sequenced end hitting it.
# FeatureCounts here requires overlap by a sequenced end. A mate can
# overlap two peaks, and -O credits each. Marked duplicates are kept.
assignment <- function(mode) {
  prefix <- paste0("fc_",mode,".txt")
  provisional <- file.path(tempdir(),prefix)
  args <- c("-F","SAF","-a",saf,"-o",provisional,"-T",threads,"-Q","15","-O","--primary",
            if (mode=="frags") "-p","--tmpDir",tempdir(),samples$bam)
  cat("Running",tool,paste(args,collapse=" "),"\n")
  status <- system2(tool,args)
  if (status!=0) stop("featureCounts failed in ",mode)
  counts <- data.table::fread(provisional,skip=1L,data.table=FALSE,check.names=FALSE)
  stopifnot(identical(counts$Geneid,sites$GeneID),identical(names(counts)[7:18],samples$bam),
            all(counts$Start==sites$Start),all(counts$End==sites$End),identical(counts$Chr,sites$Chr))
  # Keep the original file header and exact command alongside a
  # separate compact assignment summary per biological sample.
  gzip <- file.path(out,paste0(prefix,".gz"))
  stopifnot(system2("gzip",c("-c",provisional),stdout=gzip)==0)
  file.copy(paste0(provisional,".summary"),file.path(out,paste0(prefix,".summary")),overwrite=TRUE)
  summary <- read.delim(paste0(provisional,".summary"),check.names=FALSE)
  stopifnot(identical(names(summary)[-1],samples$bam))
  data.frame(library=samples$library,unit=mode,peak_assignments=colSums(counts[7:18]),
     assigned=as.numeric(summary[summary$Status=="Assigned",-1L]),row.names=NULL)
}

# 2. Count each mate first. Repeat with a single contribution by
# a pair to each interval. Section 64f makes the two assignments
# inspectable in R and tests moving the left edge by one base.
reads <- assignment("reads")
pairs <- assignment("frags")
print(data.frame(library=reads$library,ratio=reads$peak_assignments/pairs$peak_assignments))
write_precise(rbind(reads,pairs),file.path(out,"assignments.tsv"))
cat("Saved both full laboratory interval matrices in",out,"\n")
