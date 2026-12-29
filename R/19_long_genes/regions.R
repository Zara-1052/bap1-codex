# 19_long_genes/regions.R
# mm10, 0-based half-open coordinates. 19a introduces the gene universe.
# Contact and PC1 matrices use overlap widths. DNA uses the common CpG count.
source("shared/intervals.R")
autosomes <- paste0("chr",1:19)
contact_panels <- c("brd4_loss","etv1_loss","etv1_gain")
replicates <- paste0(rep(c("ctrl","mut"),each = 3),"_M",rep(1:3,2))
lab_maps <- c(paste0("P13_",replicates),paste0("adult_",replicates))

read_long <- function(path) data.table::fread(path,sep = "\t",nThread = 1,data.table = FALSE,
                                  check.names = FALSE,na.strings = c("NA",""))
# Keep the unrounded computational object as well as every historical
# text boundary used as input. The source usually wrote ten digits before
# re-reading an assay. Tables without that convention retain full precision.
historical_digits <- function(x,n = 10L) {
  for (field in names(x)[vapply(x,is.double,logical(1))]) {
    valid <- is.finite(x[[field]])
    x[[field]][valid] <- as.numeric(sprintf(paste0("%.",n,"g"),x[[field]][valid]))
  }
  x
}
write_long <- function(x,path,digits = NULL) {
  if (!is.null(digits)) {
    saveRDS(x,sub("\\.tsv(\\.gz)?$","_unrounded.rds",path))
    x <- historical_digits(x,digits)
  }
  readr::write_tsv(x,path,na = "",num_threads = 1)
  cat(path,nrow(x),"rows,",ncol(x),"columns\n")
}
# Read both masks independently. Return one pair of flags per region.
mask_flags <- function(x,root = "/data2/codex/repos/mariner_hi-c") {
  read_mask <- function(path) {
    bed <- read.delim(file.path(root,path),header = FALSE,quote = "")
    masks <- data.frame(chrom = bed[[1]],start = bed[[2]],end = bed[[3]])
    masks[masks$chrom %in% x$chrom, ]
  }
  cre <- overlaps_bed(x,read_mask("tads/cre_artifact_blacklist.bed"))
  artifact <- overlaps_bed(x,read_mask("abc/reference/mm10_merged_blacklist.bed"))
  data.frame(cre,artifact,clean = !cre & !artifact)
}
# Map each interval to its overlap with disjoint bins. A genomic bin can
# support several genes. Never count an overlapped base twice within a gene.
overlap_widths <- function(regions,bins) {
  matches <- GenomicRanges::findOverlaps(as_bed_ranges(regions),as_bed_ranges(bins),ignore.strand = TRUE)
  i <- S4Vectors::queryHits(matches)
  j <- S4Vectors::subjectHits(matches)
  common <- pmin(regions$end[i],bins$end[j])-pmax(regions$start[i],bins$start[j])
  stopifnot(all(common > 0))
  weights <- Matrix::sparseMatrix(i = i,j = j,x = as.numeric(common),dims = c(nrow(regions),nrow(bins)))
  width <- Matrix::rowSums(weights)
  if (any(width > regions$end-regions$start)) {
    print(regions[which(width > regions$end-regions$start)[1], ])
    stop("A bin overlap contributed twice")
  }
  list(weights = weights,width = width)
}
divide_supported <- function(x,total) {
  total[total <= 0] <- NA_real_
  x/total
}
