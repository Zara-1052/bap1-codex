# 59_cerebellar_dnmt/protected_seeds.R
# A converted 32-base segment in each mate must occur exactly once
# over both strands of the full reference including alternate contigs.
# Biostrings supplies exact string lookup. Sequence orientation, offsets,
# admissible hits and their counting unit are specified here.
source("59_cerebellar_dnmt/alignment_inputs.R")
seed_skip <- 8L
seed_width <- 32L
maximum_insert <- 1000L
minimum_quality <- 20L
reverse_sequence <- function(x) {
  as.character(Biostrings::reverseComplement(Biostrings::DNAStringSet(x)))
}
pair_seeds <- function(pairs) {
  one <- function(x,second) {
    bases <- substr(x,seed_skip+1L,seed_skip+seed_width)
    if (second) bases <- reverse_sequence(bases)
    usable <- nchar(bases)==seed_width & !grepl("[^ACGT]",bases)
    result <- chartr("C","T",bases)
    result[!usable] <- NA_character_
    result
  }
  data.frame(first=one(pairs$r1,FALSE),second=one(pairs$r2,TRUE))
}
full_contig <- function(path,chrom,n) {
  region <- GenomicRanges::GRanges(chrom,IRanges::IRanges(start=1L,end=n))
  seq <- Rsamtools::scanFa(Rsamtools::FaFile(path),param=region)[[1L]]
  stopifnot(length(seq)==n)
  seq
}
# Only the first hit is needed for a word with more than one
# placement. Retain the multiplicity so those words are excluded.
contig_seeds <- function(queries,genome,chrom) {
  dict <- Biostrings::PDict(Biostrings::DNAStringSet(queries))
  hits <- lapply(0:1,function(strand) {
    sequence <- if (strand==0) genome else Biostrings::reverseComplement(genome)
    converted <- Biostrings::chartr("C","T",sequence)
    where <- Biostrings::startIndex(Biostrings::matchPDict(dict,converted))
    n <- lengths(where)
    index <- which(n>0L)
    data.frame(key=queries[index],chrom=rep(chrom,length(index)),strand=rep(strand,length(index)),
               hits=n[index],start=vapply(where[index],function(x) x[1]-1L,0L),
               length=rep(length(genome),length(index)),row.names=NULL)
  })
  dplyr::bind_rows(hits)
}
unique_locations <- function(hits) {
  frequency <- rowsum(hits$hits,hits$key,reorder=FALSE)
  one <- rownames(frequency)[frequency[,1]==1L]
  selected <- hits[match(one,hits$key),]
  stopifnot(!anyDuplicated(selected$key),all(selected$hits==1))
  selected
}
# On the reference strand the first seed starts eight bases into
# mate one. The second ends eight bases before the fragment end.
seed_pairs <- function(pairs,seeds,hits) {
  unique <- unique_locations(hits)
  a <- unique[match(seeds$first,unique$key),]
  b <- unique[match(seeds$second,unique$key),]
  seeded <- complete.cases(seeds)
  both <- seeded & !is.na(a$chrom) & !is.na(b$chrom)
  start <- a$start-seed_skip
  end <- b$start+seed_skip+seed_width
  width <- end-start
  ok <- both & a$chrom==b$chrom & a$strand==b$strand & start>=0L & end<a$length &
        width>=pmax(nchar(pairs$r1),nchar(pairs$r2)) & width<=maximum_insert
  stopifnot(!anyNA(ok))
  data.frame(run=pairs$run,fragment=pairs$fragment,seeded,unique_both=both,
       consistent=ok,chrom=a$chrom,strand=a$strand,start,end,contig_length=a$length)
}
