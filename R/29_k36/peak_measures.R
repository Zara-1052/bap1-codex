# 29_k36/peak_measures.R
# Recover each 29k12 query by its original landmark. For the reduced
# 29k10 table first recover the key by the unique GENCODE ID and check
# all endpoints. A missing contrast is distinct from a zero change.
source("29_k36/replicate_panels.R")
source("29_reference/reference_alignment.R")
scale_root <- "29_k36/tables/scales"
peak_counts <- function(d,assay="ub") {
  counts <- readRDS("29_k36/tables/count_positions.rds")
  if (assay=="genes") {
    key <- readRDS(file.path(landmark_root,"genes_anchor.rds"))
    stopifnot(!anyDuplicated(key$ensembl))
    ids <- key$landmark[match(d$ensembl,key$ensembl)]
    start <- d$start
    end <- d$end
  } else {
    ids <- d$landmark
    start <- d$center-2000L
    end <- d$center+2001L
  }
  index <- match(ids,counts$landmark)
  bad <- which(is.na(index) | d$chrom!=counts$chrom[index] | start!=counts$start[index] | end!=counts$end[index])
  if (length(bad)) stop("Mismatched count query ",ids[bad[1L]])
  stopifnot(!anyDuplicated(ids),!anyDuplicated(counts$landmark))
  counts[index,!c("landmark","chrom","start","end")]
}
