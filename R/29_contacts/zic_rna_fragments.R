# 29_contacts/zic_rna_fragments.R
# Apply the original ISR orientation before collapsing a fragment.
# Distinct RNA strands with a shared read name stay separate here.
source("12_splicing/read_blocks.R")
rna_endpoints <- c("body","clear_body","exon","clear_exon","intron","spliced",
                   "annotated_splice","opposite","first2kb","next8kb","after10kb")

# Read a single indexed range, preserving query name plus strand.
# 12d's reader excludes unmapped, secondary, supplementary and
# QC-failed records, then requires the unique alignment tag NH=1.
# No additional MAPQ, read-duplicate or two-mate filter applies.
rna_fragments <- function(bam,chr,left,right) {
  x <- unique_primary_reads(bam,chr,left,right)
  first <- bitwAnd(x$flag,64L)!=0L
  second <- bitwAnd(x$flag,128L)!=0L
  reverse <- bitwAnd(x$flag,16L)!=0L
  x$strand <- ifelse(first==reverse,"+","-")
  x <- x[first!=second,]
  id <- paste(x$qname,x$strand)
  key <- match(id,unique(id))
  fragments <- data.table(id=key[!duplicated(id)],name=x$qname[!duplicated(id)],
                          strand=x$strand[!duplicated(id)])
  blocks <- cigar_blocks(x,c("M","=","X"))
  skipped <- cigar_blocks(x,"N")
  junctions <- unique(data.table(id=key[skipped$read_index],
                                intron_start=IRanges::start(skipped$ranges)-1L,
                                intron_end=IRanges::end(skipped$ranges)))
  list(fragments=fragments,blocks=blocks$ranges,id=key[blocks$read_index],junctions=junctions)
}
# A given query can touch two bins. Count it once in each bin with
# at least one aligned base, excluding gaps even within a spliced read.
tile_counts <- function(reads,starts,width) {
  ranges <- IRanges::IRanges(starts+1L,width=width)
  hit <- IRanges::findOverlaps(ranges,reads$blocks)
  pairs <- unique(data.table(tile=S4Vectors::queryHits(hit),id=reads$id[S4Vectors::subjectHits(hit)]))
  plus <- reads$fragments$strand[pairs$id]=="+"
  data.table(start=starts,plus=tabulate(pairs$tile[plus],length(starts)),
             minus=tabulate(pairs$tile[!plus],length(starts)),end=starts+width)
}
# A query is counted if any aligned block from either member of the
# retrieved pair intersects the BED range. Return one flag per fragment.
any_aligned <- function(reads,start,end) {
  good <- which(end>start)
  ranges <- IRanges::IRanges(start[good]+1L,end[good])
  hits <- IRanges::findOverlaps(reads$blocks,ranges)
  reads$fragments$id %in% reads$id[S4Vectors::queryHits(hits)]
}
# The original lookup retrieved alignments anew inside each gene.
# A mate entirely outside that request cannot add a hit to the gene.
classify_gene <- function(reads,target,annotation,exon_table,annotated_junctions) {
  name <- target$gene_symbol
  left <- target$start
  right <- target$end
  adjacent <- annotation[chrom==target$chrom & start<right & end>left & gene_id!=target$gene_id]
  same_side <- adjacent[strand==target$strand]
  other_side <- adjacent[strand!=target$strand]
  exons <- exon_table[gene==name]
  fragments <- copy(reads$fragments)
  body_hit <- any_aligned(reads,left,right)
  ambiguous <- any_aligned(reads,same_side$start,same_side$end)
  opposite_gene <- any_aligned(reads,other_side$start,other_side$end)
  exonic <- any_aligned(reads,exons$start,exons$end)
  fragments[,opposite:=body_hit & strand!=target$strand]
  fragments[,shared:=body_hit & !opposite & ambiguous]
  fragments[,body:=body_hit & !opposite & !shared]
  fragments[,exon:=body & exonic]
  fragments[,intron:=body & !exonic]
  fragments[,clear_body:=body & !opposite_gene]
  fragments[,clear_exon:=clear_body & exonic]
  # A single known junction is sufficient. A second mate crossing
  # the same junction has already been collapsed within a fragment.
  known <- annotated_junctions[gene==name,.(intron_start,intron_end)]
  splice <- reads$junctions[id %in% fragments[body==TRUE,id]]
  splice[,annotated:=FALSE]
  splice[known,on=.(intron_start,intron_end),annotated:=TRUE]
  fragments[,spliced:=id %in% splice$id]
  fragments[,annotated_splice:=id %in% splice[annotated==TRUE,id]]
  # Gene-relative windows are clipped to the annotated body. A fragment
  # spanning a boundary is allowed in both neighboring windows.
  segment <- function(from,to) {
    if (target$strand=="+") {
      start <- left+from
      end <- min(right,left+to)
    } else {
      start <- max(left,right-to)
      end <- right-from
    }
    fragments$body & any_aligned(reads,start,end)
  }
  fragments[,first2kb:=segment(0L,2000L)]
  fragments[,next8kb:=segment(2000L,10000L)]
  fragments[,after10kb:=segment(10000L,right-left)]
  stopifnot(all(fragments$body==fragments$exon+fragments$intron))
  counts <- as.data.table(as.list(colSums(fragments[,..rna_endpoints])))
  splice_counts <- splice[,.(n=.N),by=.(intron_start,intron_end,annotated)]
  if (nrow(splice_counts)) {
    splice_counts[,c("chrom","strand"):=.(target$chrom,target$strand)]
    setcolorder(splice_counts,c("chrom","intron_start","intron_end","strand","n","annotated"))
  }
  list(fragments=fragments,counts=counts,splice=splice_counts)
}
