# 31_panels/section_31a1_adult_tracks.R
# What value did a single adult PC1 bedGraph contribute to HOMER's 25 kb table?
# Unit  one chromosome interval and up to six measured library scores
# Inputs  mariner late tagdirs.25x50kb.PC1.txt and six same-width bedGraphs
# Outputs  tables/homer/{adult_tracks.rds,track_files.tsv,missing_tracks.tsv,
#          track_precision.tsv,example_widths.tsv}
# Working directory  research/R. Rscript 31_panels/section_31a1_adult_tracks.R

library(data.table)
source("shared/measurements.R")
source("shared/precision.R")
setDTthreads(1L)
root <- file.path(Sys.getenv("REPOS","/data2/codex/repos"),
                  "mariner_hi-c/tads/tad-pc-analysis/inputs/late/tags")
out <- "31_panels/tables/homer"
dir.create(out,showWarnings=FALSE,recursive=TRUE)
samples <- c(paste0("ctrl_M",1:3),paste0("mut_M",1:3))
reference <- file.path(root,"ctrl_M1/tagdirs.25x50kb.PC1.txt")
keys <- c("chrom","start","end")
locations <- fread(reference,select=1:4,col.names=c("id",keys))
stopifnot(!anyDuplicated(locations,by=keys),all(locations$end-locations$start==25000L))

# 31a1.1  Keep only reference bins with signal in all six libraries
# The source's -noblanks setting drops missing intervals. A measured
# zero is a valid observation. Both ends of a bedGraph row must match.
files <- list()
signal <- matrix(NA_real_,nrow(locations),length(samples),dimnames=list(NULL,samples))
for (sample in samples) {
    path <- file.path(root,sample,"tagdirs.25x50kb.PC1.bedGraph")
    d <- fread(path,skip=1L,header=FALSE,col.names=c(keys,"pc1"))
    stopifnot(!anyDuplicated(d,by=keys),all(d$end-d$start==25000L),all(d$start%%25000L==0L))
    position <- d[locations,on=keys,which=TRUE]
    signal[,sample] <- d$pc1[position]
    files[[sample]] <- data.table(sample,path,sha256=digest::digest(file=path,algo="sha256"),
        available=nrow(d),used=sum(!is.na(position)),outside_target=nrow(d)-sum(!is.na(position)))
}
missing <- which(is.na(signal),arr.ind=TRUE)
excluded <- cbind(locations[missing[,1]],sample=samples[missing[,2]])
keep <- complete.cases(signal)
cat(nrow(locations),"starting bins.",sum(!keep),"lack at least one score.\n")
print(head(excluded))
write_precise(rbindlist(files),file.path(out,"track_files.tsv"))
write_precise(excluded,file.path(out,"missing_tracks.tsv"))

# 31a1.2  Trace one bin through the original fixed-window arithmetic
# HOMER reads bedGraph into a single-precision value and adds one to
# the start. At this aligned interval it counts 25,000 covered bases,
# while the original peak start and end give an inclusive length 25,001.
# A previous bin ending exactly on the left boundary fails its strict
# overlap predicate. Retain its convention and a BED-width sensitivity.
selected <- locations[keep]
raw <- signal[keep,,drop=FALSE]
value <- float32(raw)
width <- selected$end-selected$start
weighted <- value*width/(width+1L)
print_three <- function(z) {
    q <- as.numeric(sprintf("%.3f",z))
    dim(q) <- dim(z)
    dimnames(q) <- dimnames(z)
    q
}
original <- print_three(weighted)
bed <- print_three(value)
example <- which(original[,"ctrl_M1"]!=bed[,"ctrl_M1"])[1]
trace <- data.table(id=selected$id[example],sample=samples,bedgraph=raw[example,],
            single=value[example,],numerator=value[example,]*width[example],
            denominator=width[example]+1L,fixed=weighted[example,],
            recorded=original[example,],bed=bed[example,])
print(trace)
write_precise(trace,file.path(out,"example_widths.tsv"))

# 31a1.3  Separate the coordinate choice from finite storage precision
# These alternatives belong to the adult input files only. The six
# corresponding P13 paper bedGraphs were not retained in this folder.
support <- data.table(sample=samples,measured=nrow(value),
   width_changes=colSums(original!=bed),
   storage_changes=colSums(original!=print_three(raw*width/(width+1L))))
print(support)
write_precise(support,file.path(out,"track_precision.tsv"))
saveRDS(list(locations=selected,raw=raw,fixed=original,bed=bed),file.path(out,"adult_tracks.rds"))
cat("Saved the full library matrix, missing intervals and two width choices in",out,"\n")
