# 53_sequence/word_grid.R
# One integer per center at the given zero-based coordinates. The two
# central bases are fixed to CG for lookup even in the shifted control.
# A negative code explicitly records a missing or ambiguous flank.
source("shared/dyad_counts.R")
source("45_acquisition/trajectories.R")
word_code <- function(sequence,pos) {
  bases <- charToRaw("ACGT")
  digits <- rep(-1L,256)
  digits[as.integer(bases)+1L] <- 0:3
  complete <- pos>=3L & pos+4L<length(sequence)
  i <- which(complete)
  code <- integer(length(pos))
  for (offset in c(-3L,-2L,-1L,2L,3L,4L)) {
    value <- digits[1L+as.integer(sequence[pos[i]+offset+1L])]
    code[i] <- 4L*code[i]+pmax(value,0L)
    complete[i[value<0L]] <- FALSE
  }
  code[!complete] <- -1L
  code
}
reference_bytes <- function(chr) {
  genome <- BSgenome.Mmusculus.UCSC.mm10::Mmusculus
  charToRaw(as.character(genome[[chr]]))
}
check_flanks <- function(sequence,pos,code,words,probe) {
  positions <- unique(c(1L,length(pos),probe,head(which(code<0L),100L)))
  for (i in positions) {
    p <- pos[i]
    valid <- p>=3L && p+4L<length(sequence)
    word <- if (valid) rawToChar(c(sequence[(p-2L):p],charToRaw("CG"),sequence[(p+3L):(p+5L)])) else ""
    expected <- match(word,words,nomatch=0L)-1L
    if (code[i]!=expected) stop("Flank mismatch at ",p," ",word," ",code[i]," versus ",expected)
  }
  positions
}
read_words <- function(chr) readRDS(file.path("53_sequence/grid",paste0(chr,".rds")))
read_preferences <- function() readRDS("53_sequence/tables/profiles.rds")
