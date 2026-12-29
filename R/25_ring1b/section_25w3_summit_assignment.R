# 25_ring1b/section_25w3_summit_assignment.R
# Which summit window was attached to each full RING1B peak?
# Unit    One full peak and every overlapping recentered window, mm10.
# Inputs  25w1 library roster, original BAMs and peak BEDs.
# Outputs 25_ring1b/tables/full_and_summits/ primary or four-pair fit and summit assignments.
# From research/R in diffbind run
# Rscript 25_ring1b/section_25w3_summit_assignment.R

suppressPackageStartupMessages({
  library(DiffBind)
  library(DESeq2)
  library(GenomicRanges)
  library(BiocParallel)
})
source("shared/precision.R")
data.table::setDTthreads(1L)
out <- "25_ring1b/tables"
libraries <- read.delim(file.path(out,"libraries.tsv"))
version <- match.arg(Sys.getenv("BAP1_RING_PANEL","primary"),c("primary","four_pairs"))
destination <- file.path(out,"full_and_summits",version)
dir.create(destination,recursive=TRUE,showWarnings=FALSE)
workers <- as.integer(Sys.getenv("BAP1_RING_CORES","3"))
register(MulticoreParam(workers))

# 25w3.1  Refit on the original sample sheet before recentering ----
# The other lab file added April's pair without a preparation term
# and redetermined the consensus. This differs from the 25w2 count
# at a fixed set of regions. Only the primary three pairs define
# the downstream RING1B label.
use <- version=="four_pairs" | libraries$primary
sheet <- libraries[use,c("SampleID","Factor","Condition","Replicate","bamReads","Peaks","PeakCaller")]
print(sheet[,1:4])
registered <- dba(sampleSheet=sheet)
registered$config$cores <- workers
counts <- dba.count(registered,summits=TRUE)
contrast <- dba.contrast(counts,categories=DBA_CONDITION,minMembers=2)
fit <- dba.analyze(contrast)
report <- dba.report(fit,contrast=1,th=1,DataType=DBA_DATA_GRANGES)
print(table(report$FDR<.05,report$Fold>0))
scores <- dba.peakset(fit,bRetrieve=TRUE,DataType=DBA_DATA_GRANGES)
write_precise(as.data.frame(scores),file.path(destination,"normalized.tsv.gz"))
write_precise(as.data.frame(report),file.path(destination,"full.tsv.gz"))
raw <- lapply(fit$peaks,function(x)x[,c(1:3,match("Reads",names(x)))])
names(raw) <- sheet$SampleID
saveRDS(list(raw=raw,depth=dba.show(fit),normalization=dba.normalize(fit,bRetrieve=TRUE),
             before=counts$peaks[[1]][,1:3],design=design(fit$DESeq2$DEdata)),
        file.path(destination,"count_inputs.rds"))
saveRDS(list(contrast=contrast,report=report),file.path(destination,"summit_inputs.rds"))

# 25w3.2  A second count supplies positions, independently of the FDR ----
# Recenter the pre-blacklist consensus by 200 bases on each side.
# A window can touch more than one full peak. A peak can touch several
# windows. Preserve all such matches before taking the first overlap
# in package order, as the laboratory annotation did. To rerun this
# section alone, read summit_inputs.rds into the two objects above.
recentered <- dba.count(contrast,summits=200)
summits <- dba.peakset(recentered,bRetrieve=TRUE,DataType=DBA_DATA_GRANGES)
saveRDS(summits,file.path(destination,"recentered.rds"))
print(table(width_bp=width(summits)))
# Nearby windows can merge during the recount. Inspect any such case.
print(summits[width(summits)!=401L])
hits <- findOverlaps(report,summits,ignore.strand=TRUE)
first <- findOverlaps(report,summits,ignore.strand=TRUE,select="first")
n_per_full <- countQueryHits(hits)
n_per_summit <- countSubjectHits(hits)
overlaps <- data.frame(source_row=queryHits(hits),window=subjectHits(hits))
overlaps$selected <- overlaps$window==first[overlaps$source_row]
print(table(matches=n_per_full))
print(table(peaks=n_per_summit))
print(head(overlaps[n_per_full[overlaps$source_row]>1L,]))
write_precise(overlaps,file.path(destination,"all_overlaps.tsv.gz"))
write_precise(data.frame(window=seq_along(summits),seqnames=as.character(seqnames(summits)),
                         start=start(summits),end=end(summits),peaks=n_per_summit),
              file.path(destination,"summits.tsv.gz"))

# 25w3.3  Attach the selected coordinates without losing any full peak ----
# Use the original report order. Source rows are one-based and link
# to chapter 46. Inspect no-match rows and reused windows separately.
peak <- as.data.frame(report)
names(peak)[1:3] <- c("Peak_Chr","Peak_Start","Peak_End")
annotation <- data.frame(Summit_Chr=as.character(seqnames(summits))[first],
                         Summit_Start=start(summits)[first],Summit_End=end(summits)[first],peak)
write_precise(annotation,file.path(destination,"annotated.tsv.gz"))
exceptions <- data.frame(source_row=seq_along(first),first=first,matches=n_per_full,
                         windows_reused=n_per_summit[first]>1L)
exceptions <- exceptions[is.na(first) | n_per_full!=1L | exceptions$windows_reused,]
print(head(exceptions))
write_precise(exceptions,file.path(destination,"nonunique.tsv"))
cat("Saved",version,"with",nrow(annotation),"full calls,",length(summits),"summits and",
    nrow(exceptions),"ambiguous or unmatched full peaks in",destination,"\n")
