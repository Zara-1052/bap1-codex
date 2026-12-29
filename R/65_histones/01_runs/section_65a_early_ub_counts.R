# 65_histones/01_runs/section_65a_early_ub_counts.R
# How much of the P12 H2AK119ub comparison depends on the interval and counting unit?
# Unit    One consensus region and one of eight indexed P12 chromatin libraries.
# Inputs  20a and 63a library mappings, P12_K119ubsamples_instance.csv, SEACR peaks and alignment BAMs.
# Outputs 65_histones/01_runs/early_ub/{samples.tsv,initial.rds,full.rds,summit.rds}.
# From research/R in diffbind run   Rscript 65_histones/01_runs/section_65a_early_ub_counts.R

suppressPackageStartupMessages({library(DiffBind);library(BiocParallel)})
source("shared/precision.R")
out <- "65_histones/01_runs/early_ub"
lab <- Sys.getenv("LAB_2","/data2/rs_256")
sheet <- file.path(lab,"workdir/DPA/samplesheets/P12_K119ubsamples_instance.csv")
registry <- read.delim("20_fragments/tables/local_bams.tsv")
chromatin <- read.delim("63_chromatin_identity/tables/libraries.tsv")
stage <- Sys.getenv("HISTONE_COUNT","both")
stopifnot(stage %in% c("both","full","summit"))
dir.create(out,recursive=TRUE,showWarnings=FALSE)
register(SerialParam())
data.table::setDTthreads(1L)
cat("DiffBind",as.character(packageVersion("DiffBind")),"in",R.version.string,"\n")

# 1. Use file identity, not a guessed collection date, to link
# each sample-sheet row. Keep the raw tissue labels separate from
# the earlier suspect grouping considered later in this chapter.
samples <- read.csv(sheet,fileEncoding="UTF-8-BOM")
a <- match(samples$bamReads,registry$bam)
b <- match(samples$bamReads,chromatin$path)
info <- data.frame(samples,library=registry$sample[a],sweep=chromatin$library[b],
     age=registry$stage[a],code=as.integer(sub("^index_([0-9]+)_.*","\\1",basename(samples$bamReads))),
     dated_peaks=sub("^_?([0-9]{6}).*","\\1",basename(samples$Peaks)),
     bam=file.exists(samples$bamReads),indexed=file.exists(paste0(samples$bamReads,".bai")),
     peaks=file.exists(samples$Peaks))
print(info[c("SampleID","library","Condition","Replicate","code","dated_peaks","bam","indexed","peaks")])
bad <- with(info,is.na(library) | is.na(sweep) | library!=sweep | age!="P12" |
    !bam | !peaks | !indexed | Factor!="H2AK119ub" | SampleID!=paste0(Condition,Replicate)) |
    samples$Condition!=registry$gt[a] | samples$Condition!=chromatin$label[b]
if (any(bad)) {
  print(info[bad,])
  stop("A P12 alignment or peak-file assignment needs review")
}
stopifnot(!anyDuplicated(info$library),nrow(info)==8L,
          all(table(info$Condition,info$Replicate)==1L))
write_precise(info,file.path(out,"samples.tsv"))

# 2. Build a DiffBind consensus from the eight SEACR BEDs.
# A merged peak needs support in two libraries, regardless of
# genotype. A later section checks the interval rules directly.
stopifnot(packageVersion("DiffBind")=="3.16.0",packageVersion("DESeq2")=="1.46.0")
initial <- dba(sampleSheet=samples)
initial$config$RunParallel <- FALSE
initial$config$cores <- 1L
print(initial)
print(initial$config$mapQCth)
saveRDS(initial,file.path(out,"initial.rds"))

# 3. TRUE asks for summit information without centering. Keep
# duplicates and require the default maximum-sample RPKM of one.
# The resulting library sizes count individual mates in this pass.
if (stage %in% c("both","full")) {
  cat(format(Sys.time(),tz="UTC"),"starting the full interval count\n")
  full <- dba.count(initial,summits=TRUE,minOverlap=2,filter=1,bRemoveDuplicates=FALSE,bParallel=FALSE)
  full$config$RunParallel <- FALSE
  saveRDS(full,file.path(out,"full.rds"))
  print(dba.show(full))
}

# 4. Start again at exactly the same consensus. Re-centering on
# the summit asks a second question and invokes paired-end counting.
# This is a within-assay comparison with the libraries held constant.
if (stage %in% c("both","summit")) {
  cat(format(Sys.time(),tz="UTC"),"starting the 401 bp recount\n")
  summit <- dba.count(initial,summits=200,minOverlap=2,filter=1,bRemoveDuplicates=FALSE,bParallel=FALSE)
  summit$config$RunParallel <- FALSE
  saveRDS(summit,file.path(out,"summit.rds"))
  print(dba.show(summit))
}
cat("Saved",stage,"P12 count objects in",out,"\n")
print(sessionInfo())
