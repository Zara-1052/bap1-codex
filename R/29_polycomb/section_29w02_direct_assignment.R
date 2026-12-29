# 29_polycomb/section_29w02_direct_assignment.R
# How does each split RNA alignment contribute to the local count?
# Unit    A unique fragment name and region ID, counted once even when both mates overlap.
# Inputs  34a BAM paths and chromosome decoder, 29w01 interval coordinates and sample roster.
# Outputs 29_polycomb/tables/window_rna/direct/ complete independent interval counts by library.
# From research/R in mariner_env run
# Rscript 29_polycomb/section_29w02_direct_assignment.R

source("34_regional/rna_blocks.R")
source("shared/precision.R")
setDTthreads(1L)
out <- "29_polycomb/tables/window_rna"
destination <- file.path(out,"direct")
dir.create(destination,showWarnings=FALSE)
files <- fread("34_regional/tables/rna_bin_library_map.tsv")[stage=="adult"]
sizes <- fread("04_reference/tables/sequence.tsv")
regions <- fread(file.path(out,"regions.saf"))
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
stopifnot(nrow(files)==14L,!anyDuplicated(regions$GeneID))

# 29w02.1  A genomic interval between mate ends need not be transcribed ----
# Use actual aligned M, = and X CIGAR operations only. The historical
# independent query required each overlapping read itself to pass
# MAPQ 30, both ends mapped and exactly one reported locus.
support <- function(reads,windows) {
  eligible <- bitwAnd(reads$flag,12L)==0L & reads$quality>=30L & reads$alignments==1L
  stopifnot(!anyNA(eligible))
  x <- reads[eligible]
  aligned <- cigarRangesAlongReferenceSpace(x$cigar,pos=x$start,ops=c("M","=","X"),
                                            drop.empty.ranges=TRUE)
  blocks <- unlist(aligned,use.names=FALSE)
  owner <- rep.int(seq_len(nrow(x)),elementNROWS(aligned))
  targets <- IRanges(windows$Start,windows$End)
  hits <- findOverlaps(blocks,targets)
  h <- owner[queryHits(hits)]
  id <- subjectHits(hits)
  # The same pair may touch two different regions. Collapse only
  # within a specific region, preserving every such assignment.
  evidence <- data.table(region=id,fragment=x$fragment[h])
  assigned <- unique(evidence)
  list(count=tabulate(assigned$region,nbins=nrow(windows)),
       examples=head(assigned[,.(fragment,region)],3L),
       diagnostics=data.table(records=nrow(reads),eligible=sum(eligible),aligned_blocks=length(blocks),
                    raw_hits=length(hits),unique_hits=nrow(assigned),assigned=uniqueN(assigned$fragment)))
}

# 29w02.2  Apply the same rule on all 19 autosomes ----
# Save counts, summary totals and examples. The fragment identifier
# is needed to collapse hits but does not enter the public tables.
count_library <- function(i) {
  sample <- files$te_sample[i]
  path <- files$path[i]
  counts <- integer(nrow(regions))
  audit <- list()
  for (chr in paste0("chr",1:19)) {
    k <- which(regions$Chr==chr)
    reads <- read_chromosome(path,chr,sizes[chrom==chr,length])
    x <- support(reads,regions[k])
    counts[k] <- x$count
    audit[[chr]] <- x$diagnostics
    if (chr=="chr1") print(data.table(sample,region=regions$GeneID[k[x$examples$region]]))
    cat(sample,chr,length(k),"intervals and",sum(x$count),"assignments\n")
    rm(reads)
    gc()
  }
  saveRDS(list(sample=sample,counts=counts,regions=regions$GeneID,
               summary=rbindlist(audit,idcol="chrom")),file.path(destination,paste0(sample,".rds")))
  sum(counts)
}
which_sample <- Sys.getenv("BAP1_POLYCOMB_RNA_SAMPLE")
chosen <- if (nzchar(which_sample)) match(strsplit(which_sample,",",fixed=TRUE)[[1]],files$te_sample) else
  seq_len(nrow(files))
stopifnot(!anyNA(chosen))
runs <- parallel::mclapply(chosen,count_library,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(runs,is.numeric,TRUE))
if (length(bad)) stop("Inspect ",files$te_sample[chosen[bad[1L]]]," ",runs[[bad[1L]]])
cat("Saved direct assignments for",length(runs),"libraries in",destination,"\n")
