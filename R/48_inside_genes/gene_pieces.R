# 48_inside_genes/gene_pieces.R
# For each input interval keep bases that belong to this interval only
# and are outside every excluded region. The one-based inclusive ranges
# in GenomicRanges are converted back to BED before returning.
source("shared/external_sites.R")
blocked_intervals <- function() {
  mariner <- file.path(Sys.getenv("BAP1_REPOS","/data2/codex/repos"),"mariner_hi-c")
  gap <- file.path(Sys.getenv("LAB_2","/data2/rs_256"),"workdir/Func_annotation_v2/mm10_gaps.bed")
  excluded <- external_landmarks(mariner)[c("cre","artifact")]
  excluded$gap <- data.table::fread(gap,header=FALSE,select=1:3,col.names=c("chrom","start","end"),
                                    data.table=FALSE)
  excluded
}
exclusive_parts <- function(query,exclude,id) {
  # disjoin gives elementary pieces whose contributing records are
  # constant throughout. Mask indices follow the query indices.
  query <- as.data.frame(query)
  exclude <- exclude[exclude$chrom %in% query$chrom, ]
  both <- rbind(query[c("chrom","start","end")],exclude[c("chrom","start","end")])
  ranges <- GenomicRanges::disjoin(as_bed_ranges(both),with.revmap=TRUE,ignore.strand=TRUE)
  parent <- S4Vectors::mcols(ranges)$revmap
  one <- which(lengths(parent)==1L)
  source <- as.integer(unlist(parent[one]))
  good <- source<=nrow(query)
  original <- source[good]
  keep <- ranges[one[good]]
  piece <- data.frame(chrom=as.character(GenomeInfoDb::seqnames(keep)),
      start=BiocGenerics::start(keep)-1L,end=BiocGenerics::end(keep))
  piece[[id]] <- query[[id]][original]
  stopifnot(all(piece$chrom==query$chrom[original]),all(piece$start>=query$start[original]),
      all(piece$end<=query$end[original]),all(piece$start<piece$end),
      GenomicRanges::isDisjoint(keep),!any(overlaps_bed(piece,exclude)))
  piece[order(piece$chrom,piece$start,piece$end,method="radix"), ]
}
four_arms <- c("lowM_lowK","lowM_highK","highM_lowK","highM_highK")
four_labels <- c("T","M","H")
pool_columns <- as.vector(outer(four_labels,0:15,paste0))
