# 69_strand_index/converted_words.R
# Each full word consists of 19 bases, the fixed converted TG and
# 19 bases. Base three needs only 31 bits for each variable flank.
# The two integer columns together are an exact lookup key.
digits40 <- function(bases,reverse=FALSE) {
  key <- rep(NA_integer_,256L)
  alphabet <- if (reverse) "TCGA" else "AGCT"
  key[utf8ToInt(alphabet)+1L] <- c(0L,1L,2L,2L)
  key[as.integer(bases)+1L]
}
read_flank <- function(digits,start,step=1L) {
  value <- digits[start]
  for (k in 1:18) value <- value*3L+digits[start+step*k]
  value
}
converted_pair <- function(digits,center,reverse=FALSE) {
  # center is one-based at the forward C of CG, T of TG or C of CA.
  # On the other strand the central letters are read in reverse.
  if (reverse) {
    left <- read_flank(digits,center+20L,-1L)
    right <- read_flank(digits,center-1L,-1L)
  } else {
    left <- read_flank(digits,center-19L)
    right <- read_flank(digits,center+2L)
  }
  data.table::data.table(left,right)
}

# A chromosome with an unbroken 80-base line in a plain FASTA can
# be read directly from the .fai byte address. Honor its actual line
# width and terminators. The reference digest is checked by the caller.
read_mm10_bytes <- function(fasta,chr) {
  index <- read.delim(paste0(fasta,".fai"),header=FALSE)
  row <- index[index$V1==chr, ]
  stopifnot(nrow(row)==1L)
  handle <- file(fasta,"rb")
  on.exit(close(handle))
  seek(handle,row$V3,origin="start")
  lines <- ceiling(row$V2/row$V4)
  x <- readBin(handle,"raw",n=as.integer(row$V2+(lines-1)*(row$V5-row$V4)))
  skip <- seq(row$V4+1L,length(x),by=row$V5)
  if (row$V5-row$V4==2L) skip <- c(skip,skip+1L)
  x <- x[-skip]
  stopifnot(length(x)==row$V2)
  x
}
