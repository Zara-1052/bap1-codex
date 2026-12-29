# 46_ring_dna/section_46a_peak_panels.R
# Which H2AK119ub and RING1B summits occupy the same tested peaks?
# Unit: one supported lab summit, counted once per original panel.
# Inputs: 40a paired summit tables, 03a full-width peaks and mm10 masks.
# Outputs: 46_ring_dna/tables/peaks.rds, peak_overlap.tsv.
# Working directory: research/R
# Rscript 46_ring_dna/section_46a_peak_panels.R

suppressPackageStartupMessages(library(dplyr))
source("shared/external_sites.R")
tables <- "46_ring_dna/tables"
dir.create(tables,recursive=TRUE,showWarnings=FALSE)
mariner <- file.path(Sys.getenv("BAP1_REPOS","/data2/codex/repos"),"mariner_hi-c")
panels <- c("ring","ub")
marks <- c("ring","ub","me3","ac","atac")
data.table::setDTthreads(1)
landmarks <- external_landmarks(mariner)

# 1. Keep the unit from the selecting assay even if a summit from the
# other assay coincides. Both panels have observed centers and outer arms.
read_summits <- function(panel) {
  x <- readRDS(file.path("40_spatial/panels",paste0(panel,"_metadata.rds")))
  x$panel <- panel
  x
}
all_sites <- bind_rows(lapply(panels,read_summits))
print(count(all_sites,panel,selected))
sites <- filter(all_sites,selected)
stopifnot(!anyDuplicated(sites[c("panel","chrom","center")]),all(sites$clean_2k))
sites$clean5 <- artifact_overlap(around_center(sites,5000L),landmarks)$clean

# 2. Test the summit base against unmasked full-width peaks of each
# mark. Keep a missing test distinct from a nonsignificant test.
peak_at_center <- function(mark) {
  peaks <- data.table::fread(file.path("03_regions/tables",paste0(mark,".tsv.gz")),
                              data.table=FALSE,na.strings="NA")
  peaks$row <- seq_len(nrow(peaks)) - 1L
  peaks <- filter(peaks,clean)
  point <- as_bed_ranges(around_center(sites,0L))
  body <- as_bed_ranges(peaks)
  stopifnot(GenomicRanges::isDisjoint(body,ignore.strand=TRUE))
  hits <- GenomicRanges::findOverlaps(point,body,ignore.strand=TRUE)
  i <- S4Vectors::queryHits(hits)
  j <- S4Vectors::subjectHits(hits)
  stopifnot(!anyDuplicated(i))
  where <- rep(NA_integer_,nrow(sites))
  where[i] <- j
  self <- which(sites$panel==mark)
  if (length(self)) stopifnot(all(peaks$row[where[self]]==sites$row[self]),
                              all(peaks$direction[where[self]]==sites$direction[self]))
  fields <- c("source_row","center","direction","Fold","FDR","Conc_ctrl","width")
  result <- peaks[where,fields]
  result$direction[is.na(where)] <- "none"
  names(result) <- paste(mark,fields,sep="_")
  result
}
overlaps <- lapply(marks,peak_at_center)
peaks <- bind_cols(sites,bind_cols(overlaps))
summary <- count(peaks,panel,ub_direction,ring_direction)
print(summary)
print(head(filter(peaks,ring_direction=="gain",ub_direction=="none") %>%
           select(panel,row,chrom,center,ring_direction,ub_direction)))
saveRDS(peaks,file.path(tables,"peaks.rds"))
data.table::fwrite(summary,file.path(tables,"peak_overlap.tsv"),sep="\t")
cat("Two panels totaling",nrow(peaks),"summits in",tables,"\n")
