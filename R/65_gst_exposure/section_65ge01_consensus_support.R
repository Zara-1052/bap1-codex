# 65_gst_exposure/section_65ge01_consensus_support.R
# Did the declared backgrounds contain every reported gain and loss in the older peak panels?
# Unit    An autosomal staged BED row for one of four chromatin assays.
# Inputs  December TAD run BEDs and mm10 permutation exclusion mask.
# Outputs 65_gst_exposure/tables/{overlap_inputs.tsv,background_rows.rds,background_sources.tsv}.
# From research/R on EC2 in mariner_env run
# Rscript 65_gst_exposure/section_65ge01_consensus_support.R

suppressPackageStartupMessages(library(GenomicRanges))
source("65_gst_exposure/local_inputs.R")
root <- file.path(drive,"workdir")
beds <- file.path(root,"overlap/runs/261206_TAD_chr1chr2_fix/beds")
mask_file <- file.path(root,"Func_annotation_v2/mm10_permutation_mask.bed")
marks <- c("ATAC","K119ub","K27ac","K27me3")
groups <- c("consensus","up","down")
read_rows <- function(path) {
  d <- data.table::fread(path,header=FALSE,select=1:3,col.names=c("chrom","start","end"),
                         quote="",data.table=FALSE)
  d$source_row <- seq_len(nrow(d))
  stopifnot(all(d$start>=0L),all(d$end>d$start))
  d
}
mask <- read_rows(mask_file)

# 1. Follow the ATAC gains at the coordinates actually staged. The
# original screen excluded the whole query interval on any mask hit.
unmasked <- function(mark,group) {
  d <- read_rows(file.path(beds,paste0(mark,"_",group,".bed")))
  d$autosome <- d$chrom %in% autosomes
  d$masked <- overlaps_bed(d,mask)
  d$use <- d$autosome & !d$masked
  d
}
control <- unmasked("ATAC","consensus")
gain <- unmasked("ATAC","up")
tested <- gain[gain$use,]
tested$overlap <- overlaps_bed(tested,control[control$use,])
print(table(tested$overlap))
print(head(subset(tested,!overlap)))

# 2. Each unmasked query contributes at most one hit, even if it
# touches multiple consensus regions. Keep the actual count for review.
rows <- summaries <- list()
paths <- mask_file
for (mark in marks) {
  collections <- setNames(lapply(groups,function(group) unmasked(mark,group)),groups)
  reference <- subset(collections$consensus,use)
  for (label in c("up","down")) {
    d <- collections[[label]]
    d$overlap_n <- countOverlaps(as_bed_ranges(d),as_bed_ranges(reference),ignore.strand=TRUE)
    rows[[paste(mark,label)]] <- d
    summaries[[paste(mark,label)]] <- data.frame(mark,group=label,rows=sum(d$use),
                                        without_consensus_overlap=sum(d$use & d$overlap_n==0))
  }
  rows[[paste(mark,"consensus")]] <- collections$consensus
  paths <- c(paths,file.path(beds,paste0(mark,"_",groups,".bed")))
}
result <- do.call(rbind,summaries)
print(result)
manifest <- data.frame(path=paths,bytes=file.size(paths),
     sha256=vapply(paths,digest::digest,character(1),algo="sha256",file=TRUE))
write_precise(manifest,file.path(local_tables,"background_sources.tsv"))
write_precise(result,file.path(local_tables,"overlap_inputs.tsv"))
saveRDS(rows,file.path(local_tables,"background_rows.rds"))
cat("Saved all 12 staged lists and eight directional overlap checks in",local_tables,"\n")
