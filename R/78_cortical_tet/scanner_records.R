# 78_cortical_tet/scanner_records.R
# Read the v3 intensity sections at absolute byte offsets. Every
# offset and ID in this archive fits an exactly represented integer.
# The header uses little-endian uint64 for version and seeks.
unsigned <- function(bytes) {
  x <- sum(as.numeric(bytes)*256^(seq_along(bytes)-1))
  if (x>=2^53) stop("Unrepresentable offset")
  x
}
decode_scanner <- function(raw,addresses) {
  stopifnot(rawToChar(raw[1:4])=="IDAT",unsigned(raw[5:12])==3)
  nf <- unsigned(raw[13:16])
  seek <- numeric(nf)
  for (k in seq_len(nf)) {
    index <- 16L+10L*(k-1L)
    names(seek)[k] <- as.character(unsigned(raw[index+1:2]))
    seek[k] <- unsigned(raw[index+3:10])
  }
  stopifnot(!anyDuplicated(names(seek)),all(seek<length(raw)))
  string <- function(name) {
    offset <- seek[[name]]+1L
    n <- as.integer(raw[offset])
    stopifnot(n>0L,n<128L)
    rawToChar(raw[offset+seq_len(n)])
  }
  n <- unsigned(raw[seek[["1000"]]+1:4])
  ids <- readBin(raw[seek[["102"]]+seq_len(4L*n)],integer(),size=4L,n=n,endian="little")
  y <- readBin(raw[seek[["104"]]+seq_len(2L*n)],integer(),size=2L,n=n,signed=FALSE,endian="little")
  stopifnot(length(y)==n,!anyNA(ids),all(ids>=0L),!is.unsorted(ids,strictly=TRUE))
  i <- match(addresses,ids)
  if (anyNA(i)) stop("Missing scanner address ",addresses[which(is.na(i))[1]])
  list(chip=string("402"),position=string("404"),intensity=y[i])
}

# Read only regular gzipped IDAT records in the supplied uncompressed
# GEO tar file. Retain archive order and check its independent listing.
# Read in memory to avoid making a second copy of the IDAT tree.
read_scans <- function(path,addresses,samples) {
  files <- utils::untar(path,list=TRUE)
  stream <- file(path,"rb")
  on.exit(close(stream))
  result <- list()
  measurements <- matrix(NA_integer_,length(addresses),length(files))
  for (k in seq_along(files)) {
    header <- readBin(stream,"raw",512L)
    name <- rawToChar(header[1:100])
    stopifnot(identical(name,files[k]),header[157]==as.raw(48L),endsWith(name,".idat.gz"))
    size <- strtoi(trimws(rawToChar(header[125:136])),base=8L)
    gzipped <- readBin(stream,"raw",size)
    if (size%%512L) readBin(stream,"raw",512L-size%%512L)
    stopifnot(length(gzipped)==size)
    record <- decode_scanner(memDecompress(gzipped,"gzip"),addresses)
    gsm <- sub("_.*","",name)
    dye <- sub("[.].*","",sub(".*_","",name))
    tag <- samples$tag[match(gsm,samples$gsm)]
    stopifnot(!is.na(tag),dye %in% c("Grn","Red"))
    result[[k]] <- data.frame(gsm,tag,dye,chip=record$chip,position=record$position)
    measurements[,k] <- record$intensity
    if (k%%16L==0) cat(k,"scanner files decoded\n")
  }
  meta <- do.call(rbind,result)
  colnames(measurements) <- paste(meta$tag,meta$dye,sep="_")
  stopifnot(!anyDuplicated(colnames(measurements)),!anyNA(measurements))
  list(meta=meta,intensity=measurements)
}
