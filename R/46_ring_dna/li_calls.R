# 46_ring_dna/li_calls.R
# Raw allC reader for the published P0 and P39 samples. Stream the
# seven-column rows, requiring each autosome to occur as a single block.
# A minus-strand call is recorded on the G, one base after the plus C.
li_strands <- function(lines) {
  x <- data.table::fread(text=paste(lines,collapse="\n"),header=FALSE,sep="\t",
      colClasses=c("character","integer","character","character","numeric","numeric","character"),
      col.names=c("chrom","pos","strand","context","modified","total","flag"),data.table=FALSE)
  stopifnot(nrow(x)==length(lines),ncol(x)==7L)
  cg <- startsWith(x$context,"CG")
  stopifnot(!any(startsWith(x$chrom[cg],"chr")))
  x <- x[cg & x$chrom %in% as.character(1:19), ]
  minus <- x$strand=="-"
  stopifnot(all(x$strand %in% c("+","-")),all(x$total>0 & x$total<=2^32-1),
    all(x$total>=x$modified & x$modified>=0),all(x$pos>=1L+minus),
    all(x$total==round(x$total)),all(x$modified==round(x$modified)))
  data.frame(code=as.integer(x$chrom)+32L*minus,dyad=x$pos-1L-minus,m=x$modified,n=x$total)
}
raw_li_counts <- function(path,reference) {
  con <- gzfile(path,"rt")
  on.exit(close(con))
  blocks <- list()
  lines_read <- 0
  coordinates <- character()
  repeat {
    lines <- readLines(con,n=500000L,warn=FALSE)
    if (!length(lines)) break
    calls <- li_strands(lines)
    lines_read <- lines_read+length(lines)
    if (!nrow(calls)) next
    if (lines_read==length(lines)) {
      # Literal walk over the first calls, independent of the table parser.
      tokens <- strsplit(lines,"\t",fixed=TRUE)
      keep <- vapply(tokens,function(v) startsWith(v[4],"CG") && v[1] %in% as.character(1:19),TRUE)
      n <- min(4000L,sum(keep))
      literal <- t(vapply(tokens[keep][seq_len(n)],function(v)
        c(as.integer(v[1])+32*(v[3]=="-"),as.integer(v[2])-1-(v[3]=="-"),as.numeric(v[5:6])),numeric(4)))
      stopifnot(all(literal==as.matrix(calls[seq_len(n), ])))
    }
    pieces <- rle(calls$code %% 32L)
    coordinates <- c(coordinates,paste0("chr",pieces$values))
    blocks[[length(blocks)+1L]] <- calls
  }
  runs <- rle(coordinates)$values
  stopifnot(setequal(runs,names(reference)),!anyDuplicated(runs))
  records <- dplyr::bind_rows(blocks)
  index <- split(seq_len(nrow(records)),paste0("chr",records$code%%32L))
  result <- diagnostics <- list()
  for (chr in names(reference)) {
    x <- records[index[[chr]], ]
    minus <- x$code>32
    stopifnot(all(diff(x$dyad+minus)>0L))
    pos <- reference[[chr]]
    j <- match(x$dyad,pos)
    valid <- !is.na(j)
    stopifnot(mean(valid)>.995)
    counts <- matrix(0,nrow=length(pos),ncol=2L)
    sums <- rowsum(x[valid,c("m","n")],j[valid],reorder=FALSE)
    counts[as.integer(rownames(sums)), ] <- as.matrix(sums)
    stopifnot(max(counts)<=2^32-1,all(counts[,1]<=counts[,2]),
              all(colSums(counts)==colSums(x[valid,c("m","n")])))
    result[[chr]] <- counts
    diagnostics[[chr]] <- data.frame(chrom=chr,observed_strands=nrow(x),mismatched=sum(!valid),
       plus=sum(!minus),minus=sum(minus),first_0based=x$dyad[1],last_0based=tail(x$dyad,1))
  }
  list(counts=result,diagnostics=dplyr::bind_rows(diagnostics),lines=lines_read)
}
