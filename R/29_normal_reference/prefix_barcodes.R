# 29_normal_reference/prefix_barcodes.R
# The template defines two 22-base sequences for each external
# reference. Retain strand separately from reagent and tag.
standard_barcodes <- function(path) {
  text <- readLines(path,warn=FALSE)
  idx <- grep("^# [A-Za-z0-9_]+ [(]A & B[)]$",text)
  labels <- sub("^# ([A-Za-z0-9_]+) [(]A & B[)]$","\\1",text[idx])
  codes <- sub("^# ","",text[rep(idx,each=2L)+1:2])
  stopifnot(length(codes)==32L,!anyDuplicated(codes),all(grepl("^[ACGT]{22}$",codes)))
  loops <- grep("^for barcode in ",text,value=TRUE)
  for (line in loops) {
    fields <- strsplit(trimws(line),"[[:space:]]+")[[1L]]
    stopifnot(identical(fields[4:(length(fields)-1L)],codes))
  }
  reverse <- as.character(Biostrings::reverseComplement(Biostrings::DNAStringSet(codes)))
  d <- data.table(mark=rep(labels,each=2L),tag=rep(c("A","B"),length(labels)))
  all <- rbind(cbind(d,direction="forward",sequence=codes),cbind(d,direction="reverse",sequence=reverse))
  stopifnot(!anyDuplicated(all$sequence))
  all
}
barcode_hits <- function(sequences,templates) {
  pattern <- paste(templates$sequence,collapse="|")
  # Match non-overlapping hits. A repeated copy of the same barcode
  # inside one read contributes only one count in this read.
  found <- regmatches(sequences,gregexpr(pattern,sequences,perl=TRUE))
  index <- match(unlist(lapply(found,unique),use.names=FALSE),templates$sequence)
  stopifnot(!anyNA(index))
  tabulate(index,nbins=nrow(templates))
}
barcode_prefix <- function(path,templates,n=100000L) {
  h <- if (endsWith(path,".gz")) gzfile(path,"rt") else file(path,"r")
  on.exit(close(h))
  text <- readLines(h,n=4L*n)
  k <- seq.int(1L,4L*n,by=4L)
  stopifnot(length(text)==4L*n,all(startsWith(text[k],"@")),all(startsWith(text[k+2L],"+")),
            all(nchar(text[k+1L])==nchar(text[k+3L])),min(nchar(text[k+1L]))>0L)
  barcode_hits(text[k+1L],templates)
}
