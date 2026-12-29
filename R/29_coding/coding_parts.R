# 29_coding/coding_parts.R
# Construct disjoint pieces of mm10 gene bodies. Input coordinates
# are BED [start,end) throughout. No strand split in the exclusion.
source("29_coding/gene_regions.R")

# Combine changes at coincident edges before evaluating overlap.
# Preserve every cutpoint in the overlap audit, even if the number
# of active genes happens to stay the same across that cutpoint.
overlap_spans <- function(genes) {
  points <- rbind(genes[,.(chrom,position=start,change=1L)],
                  genes[,.(chrom,position=end,change= -1L)])
  edges <- points[,.(delta=sum(change)),by=.(chrom,position)]
  setorder(edges,chrom,position)
  edges[,depth:=cumsum(delta),by=chrom]
  edges[,next_position:=shift(position,type="lead"),by=chrom]
  stopifnot(min(edges$depth)>=0L,all(edges[is.na(next_position),depth]==0L))
  overlap <- edges[depth>=2L,.(chrom,start=position,end=next_position)]
  stopifnot(all(touching(overlap,genes)>=2L))
  overlap
}

# Subtract masks by intersecting each original gene with every clean
# stretch on its chromosome. This preserves the original gene label
# even where two adjacent annotations share a boundary.
subtract_masks <- function(genes,bad,unique_gene=TRUE) {
  bad <- bad[chrom %in% autos]
  lengths <- fread("04_reference/tables/sequence.tsv")[chrom %in% autos]
  space <- data.table(chrom=lengths$chrom,start=0L,end=lengths$length)
  available <- GenomicRanges::setdiff(as_bed_ranges(space),as_bed_ranges(bad),ignore.strand=TRUE)
  intervals <- data.table(chrom=as.character(GenomicRanges::seqnames(available)),
                          start=IRanges::start(available)-1L,end=IRanges::end(available))
  pairs <- matches(genes,intervals)
  i <- pairs$i
  j <- pairs$j
  result <- data.table(chrom=genes$chrom[i],start=pmax(genes$start[i],intervals$start[j]),
                       end=pmin(genes$end[i],intervals$end[j]),id=genes$id[i])
  stopifnot(all(result$end>result$start),!any(touching(result,bad)>0L))
  if (unique_gene)
    stopifnot(all(touching(result,result)==1L),all(touching(result,genes)==1L))
  setorder(result,chrom,start,end)
  result
}

eligible_genes <- function(whole,parts) {
  result <- copy(whole)
  retained <- parts[,.(retained_bp=sum(end-start),parts=.N),by=id]
  stopifnot(!anyDuplicated(whole$id),all(retained$id %in% whole$id))
  i <- match(result$id,retained$id)
  result[,gene_bp:=end-start]
  result[,retained_bp:=fcoalesce(retained$retained_bp[i],0L)]
  result[,parts:=fcoalesce(retained$parts[i],0L)]
  result[,fraction:=retained_bp/gene_bp]
  result[,eligible:=retained_bp>=1000L & fraction>=.5]
  stopifnot(all(result$fraction>=0 & result$fraction<=1))
  result
}
