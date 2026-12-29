# 69_strand_index/read_placements.R
# R1 uses cycles 6 through 69 inclusive, indexed from zero. A
# centered 40-mer must lie entirely inside those 64 cycles.
source("69_strand_index/converted_words.R")
read_prefix_pairs <- function(stream,run,first,size) {
  records <- readLines(stream,n=4L*size,warn=FALSE)
  if (length(records)!=4L*size) stop(run," incomplete FASTQ block from spot ",first)
  header <- seq.int(1L,length(records),4L)
  sequence <- records[header+1L]
  quality <- records[header+3L]
  id <- first+seq_len(size)-1L
  bad <- which(!startsWith(records[header],paste0("@",run,".",id," ")) |
        !startsWith(records[header+2L],"+") | nchar(sequence)!=76L | nchar(quality)!=76L)
  if (length(bad)) stop(run," invalid R1 record ",id[bad[1]])
  list(sequence=sequence,quality=quality,spot=id)
}
# Mark all potential centers in sequence order. A T or C followed
# by G could represent an original CpG. All other positions fail.
# bases contains width consecutive bases from each read in the block.
centered_hits <- function(bases,width,initial,index) {
  before_g <- which(bases==charToRaw("G"))-1L
  offset <- (before_g-1L) %% width
  low <- initial+19L
  high <- initial+43L
  i <- before_g[offset>=low & offset<=high]
  possible <- i[bases[i]==charToRaw("C") | bases[i]==charToRaw("T")]
  keys <- converted_pair(digits40(bases),possible)
  row <- index[keys,on=c("left","right"),which=TRUE]
  keep <- which(!is.na(row))
  at <- possible[keep]
  mapping <- row[keep]
  data.frame(local=(at-1L) %/% width+1L,index=mapping,chr=index$chrom[mapping],
      pos=index$pos0[mapping],strand=index$strand[mapping],offset=(at-1L) %% width,
      y=as.integer(bases[at]==charToRaw("C")))
}
# Check each genomic base against the read in the read's orientation.
# The reduced index treats T/C symmetrically. The 64-base check permits
# only genomic C to observed T, and excludes N anywhere in the interval.
check_internal <- function(hits,bases,genome,width,initial) {
  cycle <- initial+0:63
  complement <- rep(charToRaw("N"),256L)
  complement[utf8ToInt("ACGT")+1L] <- charToRaw("TGCA")
  C <- charToRaw("C")
  Tbase <- charToRaw("T")
  N <- charToRaw("N")
  strict <- impossible <- logical(nrow(hits))
  for (chr in unique(hits$chr)) {
    j <- which(hits$chr==chr)
    h <- hits[j, ]
    reference <- genome[[chr]]
    address <- (h$local-1L)*width
    origin <- ifelse(h$strand==1L,h$pos+1L+h$offset,h$pos-h$offset)
    direction <- ifelse(h$strand==1L,-1L,1L)
    reverse <- which(h$strand==1L)
    exact <- rep(TRUE,length(j))
    over_t <- logical(length(j))
    for (k in cycle) {
      q <- bases[address+k+1L]
      p <- origin+direction*k
      if (any(p<0L | p>=length(reference))) stop("Read outside chr",chr)
      g <- reference[p+1L]
      g[reverse] <- complement[as.integer(g[reverse])+1L]
      agree <- (g==q & g!=N) | (g==C & q==Tbase)
      inner <- k>=h$offset-19L & k<=h$offset+20L
      over_t <- over_t | (inner & g==Tbase & q==C)
      if (any(inner & !agree & !(g==Tbase & q==C)))
          stop("Converted seed disagreement on chromosome ",chr," at cycle ",k)
      exact <- exact & agree
    }
    strict[j] <- exact
    impossible[j] <- over_t
  }
  data.frame(strict,incompatible=impossible)
}
