# 29_coding/gene_regions.R
# Helpers for half-open mm10 intervals. Use exact labels for the two
# gene annotations. M10 is the RNA chromosome and strand crosswalk.
source("shared/intervals.R")
source("shared/precision.R")
autos <- paste0("chr",1:19)
major <- c(autos,"chrX","chrY","chrM")
coordinates <- c("chrom","start","end")
loci <- c("Lsamp","Zbtb20","Rims1","Mctp1","Syt1","Reck","Plxnb1","Elovl2")
m25 <- function() fread("03_regions/tables/genes.tsv.gz",na.strings="NA")
m10 <- function() fread("10_rna/tables/gencode_vM10_genes_bed_coordinates.tsv",na.strings="NA")[
  biotype=="protein_coding" & chrom %in% autos]
read_intervals <- function(file) {
  b <- fread(file,select=1:3,header=FALSE,col.names=coordinates)
  if (any(b$start>=b$end)) {
    print(head(b[start>=end]))
    stop("Intervals must have positive width in ",file)
  }
  b
}
fingerprint <- function(paths) {
  unname(vapply(paths,function(path) digest::digest(file=path,algo="sha256"),character(1L)))
}
# Count original intervals touching each [start,end), optionally
# adding one base on the left. An interval merely touching an edge
# has zero overlap. A chromosome absent from the mask has zero hits.
touching <- function(x,other,extra_left=0L) {
  result <- integer(nrow(x))
  for (chr in unique(x$chrom)) {
    i <- which(x$chrom==chr)
    j <- which(other$chrom==chr)
    result[i] <- findInterval(x$end[i],sort(other$start[j]),left.open=TRUE)-
                 findInterval(x$start[i]-extra_left,sort(other$end[j]))
  }
  result
}
# Preserve the source order of multiple hits. The original helper
# used chromosome name, then query index, then target left coordinate.
matches <- function(a,b) {
  hits <- GenomicRanges::findOverlaps(as_bed_ranges(a),as_bed_ranges(b),ignore.strand=TRUE)
  i <- S4Vectors::queryHits(hits)
  j <- S4Vectors::subjectHits(hits)
  pairs <- data.table(i,j,chrom=a$chrom[i],subject_start=b$start[j])
  setorder(pairs,chrom,i,subject_start,j)
  stopifnot(identical(tabulate(i,nbins=nrow(a)),touching(a,b)))
  pairs[,.(i,j)]
}
