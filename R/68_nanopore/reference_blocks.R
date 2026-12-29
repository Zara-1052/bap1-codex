# 68_nanopore/reference_blocks.R
# Keep unknown bases separate from lower-case bases. A capitalized
# sequence alone cannot recover which member of a CpG was soft masked.
two_bit_index <- function(path) {
  con <- file(path,"rb")
  on.exit(close(con))
  signature <- readBin(con,"integer",1L,size=4L,endian="little")
  endian <- if (signature==0x1A412743) "little" else "big"
  seek(con,0)
  header <- readBin(con,"integer",4L,size=4L,endian=endian)
  stopifnot(header[1]==0x1A412743,header[2]==0L,header[4]==0L)
  locations <- integer(header[3])
  chroms <- character(header[3])
  for (i in seq_along(locations)) {
    width <- readBin(con,"integer",1L,size=1L,signed=FALSE)
    chroms[i] <- rawToChar(readBin(con,"raw",width))
    locations[i] <- readBin(con,"integer",1L,endian=endian)
  }
  stopifnot(!anyDuplicated(chroms),min(locations)>0)
  list(path=path,endian=endian,locations=setNames(locations,chroms))
}
read_two_bit <- function(index,chr) {
  con <- file(index$path,"rb")
  on.exit(close(con))
  seek(con,index$locations[chr])
  integers <- function(n) readBin(con,"integer",n=n,size=4L,endian=index$endian)
  size <- integers(1L)
  intervals <- function() {
    n <- integers(1)
    start <- integers(n)
    width <- integers(n)
    end <- start+width
    stopifnot(all(width>0),all(end<=size),all(head(end,-1L)<=tail(start,-1L)))
    list(start=start,end=end)
  }
  unknown <- intervals()
  soft <- intervals()
  stopifnot(integers(1)==0L)
  # Read four bases per byte, most significant pair first. Each
  # chromosome's last byte may have at most three padding bases.
  symbols <- charToRaw("TCAG")
  lookup <- vapply(0:255,function(byte)
      symbols[bitwAnd(bitwShiftR(byte,c(6L,4L,2L,0L)),3L)+1L],raw(4))
  blocks <- ceiling(size/4)
  sequence <- raw(4*blocks)
  block_size <- 2000000L
  for (i in seq(1,blocks,by=block_size)) {
    n <- min(blocks-i+1L,block_size)
    bytes <- readBin(con,"raw",n)
    stopifnot(length(bytes)==n)
    sequence[4*(i-1)+seq_len(n*4)] <- lookup[,as.integer(bytes)+1L]
  }
  length(sequence) <- size
  for (i in seq_along(unknown$start)) sequence[(unknown$start[i]+1L):unknown$end[i]] <- charToRaw("N")
  list(bases=sequence,soft=soft)
}
# Both interval sets are zero based and half open. Count starts before
# the query ends, subtracting blocks already ended at the query start.
masked_bases <- function(mask,start,end) {
  findInterval(end-1L,mask$start)>findInterval(start,mask$end)
}

# In a UCSC chain, the source in our comparison is the target assembly
# in the file header. Keep the destination orientation and size of each
# run. Gaps end the run and prevent an eight-base mapping across them.
chain_blocks <- function(path) {
  lines <- readLines(path)
  fields <- strsplit(trimws(lines[nzchar(trimws(lines))]),"[[:space:]]+")
  blocks <- list()
  done <- TRUE
  for (x in fields) {
    if (x[1]=="chain") {
      stopifnot(done,x[5]=="+",x[10] %in% c("+","-"))
      src <- x[3]
      ns <- as.integer(x[4])
      s <- as.integer(x[6])
      last_s <- as.integer(x[7])
      dst <- x[8]
      nd <- as.integer(x[9])
      step <- if (x[10]=="+") 1L else -1L
      d <- as.integer(x[11])
      last_d <- as.integer(x[12])
      stopifnot(0<=s,s<last_s,last_s<=ns,0<=d,d<last_d,last_d<=nd)
      done <- FALSE
      next
    }
    width <- as.integer(x[1])
    stopifnot(length(x) %in% c(1,3),!done,width>0L)
    first <- if (step==1L) d else nd-1L-d
    if (src %in% autosomes) blocks[[length(blocks)+1L]] <-
      data.frame(chrom=src,start=s,end=s+width,first,step,same=dst==src,ns,nd)
    s <- s+width
    d <- d+width
    if (length(x)==1L) {
      stopifnot(s==last_s,d==last_d)
      done <- TRUE
    } else {
      s <- s+as.integer(x[2])
      d <- d+as.integer(x[3])
    }
  }
  stopifnot(done)
  combined <- dplyr::bind_rows(blocks)
  sets <- split(combined,combined$chrom)
  stopifnot(setequal(names(sets),autosomes))
  lapply(sets,function(x) x[order(x$start,x$end), ])
}
# Return the forward C in the other assembly. In a reversed block the
# source C aligns to the target G. Step back by one for its target C.
transfer_context <- function(blocks,pos,nsource,ndest) {
  stopifnot(all(head(blocks$end,-1)<=tail(blocks$start,-1)),all(blocks$ns==nsource),
            all(blocks$nd[blocks$same]==ndest))
  i <- findInterval(pos-3L,blocks$start)
  use <- pmax(i,1L)
  ok <- i>0L & blocks$end[use]>=pos+5L & blocks$same[use]
  step <- blocks$step[use]
  dst <- blocks$first[use]+step*(pos-blocks$start[use])-(step<0)
  stopifnot(all(dst[ok]>=3L & dst[ok]+4L<ndest))
  dst[!ok] <- -1L
  step[!ok] <- 0L
  list(pos=dst,step=step)
}
