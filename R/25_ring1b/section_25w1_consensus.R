# 25_ring1b/section_25w1_consensus.R
# Which adult RING1B regions enter the laboratory three-pair analysis?
# Unit    One mm10 consensus interval or library.
# Inputs  Both Ring1B sample sheets, six peak BEDs and BAMs, 20a and 63a.
# Outputs 25_ring1b/tables/ libraries.tsv, primary.rds and lab_call.tsv.gz.
# From research/R in diffbind run
# Rscript 25_ring1b/section_25w1_consensus.R

suppressPackageStartupMessages({
  library(DiffBind)
  library(DESeq2)
  library(GenomicRanges)
  library(BiocParallel)
})
source("shared/precision.R")
data.table::setDTthreads(1L)
out <- "25_ring1b/tables"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
sheets <- "/data2/rs_256/workdir/DPA/samplesheets"
all_pairs <- read.csv(file.path(sheets,"Ring1B_instance.csv"),fileEncoding="UTF-8-BOM")
three_pairs <- read.csv(file.path(sheets,"Ring1B_instance_3rep.csv"),fileEncoding="UTF-8-BOM")
registered <- read.delim("20_fragments/tables/local_bams.tsv")
identity <- read.delim("63_chromatin_identity/tables/libraries.tsv")
workers <- as.integer(Sys.getenv("BAP1_RING_CORES","4"))
register(MulticoreParam(workers))

# 25w1.1  Which animals supplied the differential call? ----
# The August preparation is the primary three-pair experiment. April
# contributes only to the historical sensitivity analyses. The sheets
# repeat replicate number 1, so recover the pairs from the sample IDs.
stopifnot(identical(three_pairs,all_pairs[1:6,]),nrow(all_pairs)==8L)
libraries <- transform(all_pairs,id=SampleID,pair=paste0("p",sub("^[a-z]+","",SampleID)),
                       sample=paste0("Ring1B",SampleID),cond=Condition)
libraries$prep <- sub("^sorted_([0-9]+)_.*","\\1",basename(libraries$bamReads))
libraries$primary <- libraries$prep=="260810"
libraries$index <- as.integer(sub(".*_index_([0-9]+)_.*","\\1",basename(libraries$bamReads)))
library_id <- match(libraries$sample,registered$sample)
bam_id <- match(libraries$bamReads,identity$path)
conflict <- is.na(library_id) | is.na(bam_id) |
  libraries$bamReads!=registered$bam[library_id] | libraries$cond!=identity$label[bam_id] |
  libraries$index!=identity$rep[bam_id] | libraries$prep!=identity$batch[bam_id]
if (any(conflict)) {
  print(libraries[conflict,])
  stop("Unmatched library or contradictory preparation")
}
stopifnot(all(file.exists(libraries$bamReads)),all(file.exists(libraries$Peaks)),
          all(table(libraries$pair,libraries$cond)==1L),all(libraries$primary==(libraries$pair!="p4")))
print(libraries[c("id","cond","pair","prep","index","primary")])
write_precise(libraries,file.path(out,"libraries.tsv"))

# 25w1.2  Count both mates over the complete consensus intervals ----
# TRUE asks for a summit without moving the boundaries. The consensus
# requires two contributing samples. Keep duplicates, MAPQ >= 15. The
# signal filter is the package's default maximum RPKM threshold of 1.
stopifnot(packageVersion("DiffBind")=="3.16.0",packageVersion("DESeq2")=="1.46.0")
raw_peaks <- dba(sampleSheet=three_pairs)
raw_peaks$config$cores <- workers
peak_counts <- dba.count(raw_peaks,minOverlap=2,summits=TRUE,filter=1,bRemoveDuplicates=FALSE)
stopifnot(peak_counts$config$mapQCth==15L)
print(dba.show(peak_counts))
cat("Consensus before blacklist",nrow(peak_counts$peaks[[1]]),"intervals\n")

# 25w1.3  Apply the mm10 blacklist and fit mutant minus control ----
# With no input controls the default DESeq2 analysis scales by full
# library sizes. The model uses condition only. A report threshold of 1
# retains uncalled sites for comparison with the other measurements.
contrast <- dba.contrast(peak_counts,categories=DBA_CONDITION,minMembers=2)
primary <- dba.analyze(contrast)
full_report <- as.data.frame(dba.report(primary,contrast=1,th=1,DataType=DBA_DATA_GRANGES))
normalization <- dba.normalize(primary,bRetrieve=TRUE)
print(normalization)
stopifnot(normalization$norm.method=="lib",normalization$lib.method=="full",
          "Conc_mut" %in% names(full_report))
print(table(called=full_report$FDR<0.05,gain=full_report$Fold>0,useNA="always"))
print(head(full_report,3))
write_precise(full_report,file.path(out,"lab_call.tsv.gz"))
saveRDS(list(primary=primary,normalization=normalization,report=full_report,
             consensus=peak_counts$peaks[[1]][,1:3],design=design(primary$DESeq2$DEdata)),
        file.path(out,"primary.rds"))
cat("Saved primary fit and full report in",out,"\n")
print(sessionInfo())
