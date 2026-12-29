# 25_ring1b/section_25w2_fragment_recount.R
# What changes when DiffBind counts paired fragments at the same sites?
# Unit    Full consensus peak by sample for four RING1B pairs.
# Inputs  25w1 primary fit and eight BAMs on its sample sheets.
# Outputs 25_ring1b/tables/ recount.rds and three raw or normalized matrices.
# From research/R in diffbind run
# Rscript 25_ring1b/section_25w2_fragment_recount.R

suppressPackageStartupMessages({
  library(DiffBind)
  library(DESeq2)
  library(GenomicRanges)
  library(BiocParallel)
})
source("shared/precision.R")
source("25_ring1b/ring_windows.R")
data.table::setDTthreads(1L)
out <- "25_ring1b/tables"
libraries <- read.delim(file.path(out,"libraries.tsv"))
sheet <- libraries[,c("SampleID","Factor","Condition","Replicate","bamReads","Peaks","PeakCaller")]
fit <- readRDS(file.path(out,"primary.rds"))
calls <- fit$report
workers <- as.integer(Sys.getenv("BAP1_RING_CORES","4"))
register(MulticoreParam(workers))

# 25w2.1  How many observations supported each primary peak? ----
# Counted peaksets hold both Reads and Score. Their names for the
# first three columns vary between package paths. Require identity of
# coordinates across libraries before gathering the integer Reads.
library_counts <- function(db,column="Reads") {
  p <- db$peaks
  first <- p[[1]][,1:3]
  make_key <- function(x) full_key(x[[1]],x[[2]],x[[3]])
  peak <- make_key(first)
  for (x in p) {
    other <- make_key(x)
    if (!identical(peak,other)) {
      print(head(setdiff(other,peak)))
      stop("A library has different coordinates")
    }
  }
  counts <- sapply(p,function(x)x[[column]])
  colnames(counts) <- db$samples$SampleID
  if (column=="Reads") {
    stopifnot(all(counts==round(counts)),all(counts>=0))
    storage.mode(counts) <- "integer"
  }
  print(head(p[[1]],2))
  list(peak=peak,spelling=paste(first[[1]],first[[2]],first[[3]]),
       columns=names(first),matrix=counts)
}
primary <- library_counts(fit$primary)
fitted <- counts(fit$primary$DESeq2$DEdata)
fit_inputs <- data.frame(peak=primary$peak,primary$matrix,check.names=FALSE)
cat("Measured",nrow(fit_inputs),"intervals. The fitted analysis has",nrow(fitted),"rows.\n")
write_precise(fit_inputs,file.path(out,"read_counts.tsv.gz"))

# 25w2.2  Freeze the reported sites, add the fourth pair and recount ----
# Without summit calculation the package uses paired-end fragments.
# No new peak selection is allowed. Preserve sites with zero reads.
regions <- GRanges(calls$seqnames,IRanges(calls$start,calls$end))
panel <- dba(sampleSheet=sheet)
panel$config$cores <- workers
recount <- dba.count(panel,peaks=regions,summits=FALSE,filter=0,minOverlap=1)
fragment <- library_counts(recount)
normalized <- library_counts(recount,"Score")
depth <- dba.show(recount)[,c("ID","Reads")]
stopifnot(identical(depth$ID,colnames(fragment$matrix)),
          identical(fragment$peak,normalized$peak))
print(depth)
write_precise(data.frame(peak=fragment$peak,fragment$matrix),
              file.path(out,"fragment_counts.tsv.gz"))
write_precise(data.frame(peak=normalized$peak,normalized$matrix),
              file.path(out,"normalized_scores.tsv.gz"))
write_precise(depth,file.path(out,"fragment_depth.tsv"))

# 25w2.3  Separate a key-format mismatch from a removed peak ----
# Numeric coordinates can acquire scientific notation at multiples
# of ten. Trace every unmatched string before comparing the counts
# by integer positions. A filtered interval remains present in the
# original per-library peak tables even if it was absent from DESeq2.
literal_match <- match(primary$spelling,fragment$spelling)
coordinate_match <- match(primary$peak,fragment$peak)
lost <- data.frame(peak=primary$peak,formatted_key=primary$spelling,
                   matched_key=fragment$spelling[coordinate_match],
                   in_recount=!is.na(coordinate_match))[is.na(literal_match),]
print(lost)
write_precise(lost,file.path(out,"unmatched_keys.tsv"))
shared <- !is.na(coordinate_match)
stopifnot(sum(shared)==length(fragment$peak),!anyDuplicated(primary$peak),
          !anyDuplicated(fragment$peak),all(primary$matrix[shared,]==fitted))
both <- primary$matrix[shared,]
one <- fragment$matrix[coordinate_match[shared],colnames(both)]
print(data.frame(library=colnames(both),exact_double=colSums(both==2L*one),
                 different=colSums(both!=2L*one),max_difference=apply(abs(both-2L*one),2,max)))
print(quantile(both[,"ctrl1"]/one[,"ctrl1"],c(0,.01,.25,.5,.75,.99,1),na.rm=TRUE))
saveRDS(list(primary=primary,fragment=fragment,depth=depth,normalized=normalized,
             shared=shared,coordinate_match=coordinate_match,literal_match=literal_match,
             config=recount$config[c("mapQCth","bRemoveDuplicates","bUseSummarizeOverlaps")]),
        file.path(out,"recount.rds"))
cat("Saved three measurements in",out,"\n")
