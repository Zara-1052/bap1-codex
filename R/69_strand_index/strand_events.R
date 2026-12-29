# 69_strand_index/strand_events.R
# Read fixed-width paired mapper records as four unsigned 16-bit
# pieces so the low bits survive exact arithmetic. The upper half
# is always the plus-strand C position, in zero-based coordinates.
decode_events <- function(file,quality=FALSE) {
  n <- file.size(file)/8
  stopifnot(is.finite(n),n==floor(n),n>0)
  x <- matrix(readBin(file,integer(),n=4*n,size=2L,signed=FALSE,endian="little"),nrow=4L)
  stopifnot(ncol(x)==n)
  position <- x[3, ]+65536L*x[4, ]
  high <- x[2, ]
  low <- x[1, ]
  strand <- high %/% 32768L
  mate <- 1L+(high %/% 16384L) %% 2L
  offset <- (high %/% 512L) %% 32L
  insert <- 2L*(high %% 512L)+low %/% 32768L
  block <- (low %/% 2048L) %% 16L
  retained <- (low %/% 1024L) %% 2L
  phred <- low %% 1024L
  stopifnot(!is.unsorted(block),all(offset<=24L),min(position)>=0L,
    all(insert==0L | (insert>=74L & insert<=1000L)),if (quality) all(phred<94L) else all(phred==0L))

  # A paired duplicate has the same dyad, strand, mate, offset
  # and insert. The single-end comparison ignores the other end.
  # Keep the first event in file order independently of its base.
  pair_key <- position*131072+2L*high+low %/% 32768L
  single_key <- floor(pair_key/1024)
  data.frame(position,strand,mate,offset,insert,block,retained,phred,
             first_pair=insert>0L & !duplicated(pair_key),first_read=!duplicated(single_key))
}
