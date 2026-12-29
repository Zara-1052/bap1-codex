# 69_granule_dna/paired_windows.R
# The unselected sequence consists of two 151-base mates. Reuse the
# base-three key, strict match and opposite-end search from 69f. The
# granule reads permit four windows with disjoint eligible centers.
source("69_strand_index/paired_placements.R")

granule_reference <- function(fasta) {
  rows <- read.delim("69_strand_index/tables/cpg_words.tsv")
  stopifnot(identical(rows$chrom,paste0("chr",1:19)))
  lapply(seq_len(nrow(rows)),function(i) {
    seq <- read_mm10_bytes(fasta,rows$chrom[i])
    stopifnot(paste0(openssl::sha256(seq))==rows$sha256[i])
    seq
  })
}

# Work in zero-based read cycles. The same oriented R2 base sequence
# and qualities must be reversed together before choosing a window.
orient_mates <- function(reads) {
  forward <- substr(reads$a,7L,145L)
  reverse <- chartr("ACGT","TGCA",stringi::stri_reverse(substr(reads$b,11L,149L)))
  sequence <- list(forward,reverse)
  qualities <- list(substr(reads$qa,7L,145L),stringi::stri_reverse(substr(reads$qb,11L,149L)))
  primary <- list(substr(forward,1L,64L),substr(reverse,76L,139L))
  list(sequence=sequence,qualities=qualities,primary=primary,spot=reads$spot)
}

# Width 64 includes 25 distinct centers with 19 flanking bases on
# each side of the dyad. A unique 40-base key may still fail the longer
# test if the read contains an N, or if it has a C over a genomic T.
granule_window <- function(mates,mate,block,genome,index,q_min) {
  first <- 25L*if (mate==1L) block else 3L-block
  bases <- charToRaw(paste0(mates$sequence[[mate]],collapse=""))
  quality <- charToRaw(paste0(mates$qualities[[mate]],collapse=""))
  hits <- centered_hits(bases,139L,first,index)
  hits$quality <- as.integer(quality[(hits$local-1L)*139L+hits$offset+1L])-33L
  hits <- hits[hits$quality>=q_min,]
  size <- lengths(genome)[hits$chr]
  # The reverse-strand physical C corresponds to the G at pos+1.
  # Its position on the reverse-complement chromosome is size-2-pos.
  hits$cytosine <- ifelse(hits$strand==1L,size-2L-hits$pos,hits$pos)
  hits$start <- hits$cytosine-hits$offset
  inside <- hits$start+first>=0L & hits$start+first+64L<=size
  candidates <- hits[inside,]
  test <- check_internal(candidates,bases,genome,139L,first)
  exact <- candidates[test$strict,]
  list(mappings=exact,centered=nrow(hits),exact=nrow(exact))
}

# Each distinct placement in a mate must have one and only one
# opposite-mate match in the allowed interval. R2's first window in
# sequencing order starts 75 bases into its oriented 139-base sequence.
pair_granule_mate <- function(mates,mate,genome,index,q_min) {
  windows <- lapply(0:3,function(block) granule_window(mates,mate,block,genome,index,q_min))
  exact <- vapply(windows,"[[",0L,"exact")
  hits <- do.call(rbind,lapply(windows,"[[","mappings"))
  hits$block <- rep(0:3,exact)
  placement <- paste(hits$local,hits$chr,hits$strand,hits$start)
  distinct <- which(!duplicated(placement))
  partner <- mates$primary[[3L-mate]]
  start <- hits$start+if (mate==1L) 0L else 75L
  insert <- vapply(distinct,function(j) {
    mate_length(genome[[hits$chr[j]]],hits$strand[j],start[j],mate,partner[hits$local[j]])
  },0L)
  stopifnot(all(insert==0L | (insert>=74L & insert<=1000L)))
  hits$length <- insert[match(placement,placement[distinct])]

  # Require the entire tested window to lie in the inferred fragment.
  # Save fragment-relative offsets in the orientation of the converted
  # strand. A cycle on R2 counts backwards from the opposite end.
  skip <- c(6L,10L)[mate]
  if (mate==1L) {
    hits$left <- hits$start-skip
    hits$cycle <- skip+hits$offset
  } else {
    hits$left <- hits$start+139L+skip-hits$length
    hits$cycle <- skip+138L-hits$offset
  }
  contained <- hits$length>=skip+25L*hits$block+64L & hits$left>=0L &
               hits$left+hits$length<=lengths(genome)[hits$chr]
  h <- hits[contained,]
  offset <- h$cytosine-h$left
  stopifnot(all(offset>=0L & offset<h$length),
            all(offset==if (mate==1L) h$cycle else h$length-h$cycle-1L))
  calls <- data.frame(spot=mates$spot[h$local],mate=rep(mate-1L,nrow(h)),block=h$block,
                      chr=h$chr,reverse=h$strand,pos=h$pos,left=h$left,length=h$length,
                      offset,cycle=h$cycle,quality=h$quality,retained=h$y)
  counts <- data.frame(mate,block=0:3,centered=vapply(windows,"[[",0L,"centered"),
                       exact,paired=tabulate(h$block+1L,nbins=4L))
  list(calls=calls,counts=counts)
}

# A single contradictory fragment, even on another autosome, invalidates
# the whole spot. Keep overlapping mates in sequencing order for now.
granule_pairs <- function(reads,genome,index,q_min=20L) {
  mates <- orient_mates(reads)
  r1 <- pair_granule_mate(mates,1L,genome,index,q_min)
  r2 <- pair_granule_mate(mates,2L,genome,index,q_min)
  calls <- rbind(r1$calls,r2$calls)
  within_mate <- ifelse(calls$mate==0L,calls$cycle,-calls$cycle)
  calls <- calls[order(calls$spot,calls$mate,within_mate),]
  stopifnot(!anyDuplicated(calls[c("spot","mate","cycle")]))
  ends <- unique(calls[c("spot","chr","reverse","left","length")])
  conflict <- unique(ends$spot[duplicated(ends$spot)])
  clean <- calls[!calls$spot %in% conflict,]
  same <- paste(clean$spot,clean$pos)
  second <- which(duplicated(same))
  first <- match(same[second],same)
  stopifnot(all(clean$mate[first]==0L & clean$mate[second]==1L),
            !anyDuplicated(same[second]))
  qc <- data.frame(pairs=nrow(reads),measured=length(unique(clean$spot)),
                   conflict=length(conflict),overlap=length(second),
                   disagree=sum(clean$retained[first]!=clean$retained[second]),
                   events=nrow(clean),rbind(r1$counts,r2$counts))
  list(calls=calls,conflict=conflict,events=clean,qc=qc)
}

# The upper 32 bits are the zero-based forward C. Split the low half
# into two unsigned 16-bit pieces so all 64 bits are exact in R.
pack_granule <- function(x) {
  stopifnot(all(x$quality %in% 0:127),all(x$block %in% 0:3),
            all(x$length %in% 74:1000),all(x$offset>=0L & x$offset<x$length))
  low <- x$quality+128L*x$block+512L*x$mate+1024L*x$retained+2048L*(x$length%%32L)
  high <- x$length%/%32L+32L*x$offset+32768L*x$reverse
  pieces <- as.vector(rbind(low,high,x$pos%%65536L,x$pos%/%65536L))
  as.raw(rbind(pieces%%256L,pieces%/%256L))
}
