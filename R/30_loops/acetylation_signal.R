# 30_loops/acetylation_signal.R
# Read a stored summary layer of the adult H3K27ac and contact BigWigs.
# Accept the single-leaf chromosome tree and two-level zoom index in this
# group of little-endian compressed files. Native runs use shared/formats.R.
# Each summary row contains an interval, a valid-base count and a signal sum.
read_ac_zoom <- function(file,layer=1L) {
    f <- file(file,"rb")
    on.exit(close(f))
    read32 <- function() readBin(f,integer(),1L,size=4L,endian="little")
    read16 <- function() readBin(f,integer(),1L,size=2L,signed=FALSE,endian="little")
    offset <- function() {
        words <- readBin(f,integer(),2L,size=4L,endian="little")
        (words[1] %% 2^32) + words[2]*2^32
    }
    stopifnot(read32() %% 2^32==2291137574,read16()==4L,read16()>layer,layer>=1L)
    tree <- offset()
    seek(f,64+24L*(layer-1L),"start")
    span <- read32()
    reserved <- read32()
    data <- offset()
    index <- offset()
    next_span <- read32()
    seek(f,tree,"start")
    stopifnot(read32()==2026540177)
    block <- read32()
    key_bytes <- read32()
    stopifnot(read32()==8L)
    n_chr <- offset()
    reserved <- offset()
    stopifnot(read16()==1L,read16()==n_chr)
    chromosome <- character(n_chr)
    for (i in seq_len(n_chr)) {
        name <- rawToChar(readBin(f,raw(),key_bytes))
        id <- read32()+1L
        size <- read32()
        chromosome[id] <- name
    }
    # Each nonleaf record ends with a child address. At the leaves,
    # each record instead ends with an address plus a compressed size.
    seek(f,index,"start")
    stopifnot(read32()==610839776)
    block_size <- read32()
    n_records <- offset()
    seek(f,index+48,"start")
    stopifnot(read16()==0L)
    children <- read16()
    nodes <- numeric(children)
    for (i in seq_len(children)) {
        bounds <- readBin(f,integer(),4L,size=4L,endian="little")
        nodes[i] <- offset()
    }
    parts <- list()
    for (node in nodes) {
        seek(f,node,"start")
        stopifnot(read16()==1L)
        n_blocks <- read16()
        for (i in seq_len(n_blocks)) {
            bounds <- readBin(f,integer(),4L,size=4L,endian="little")
            at <- offset()
            length <- offset()
            parts[[length(parts)+1L]] <- c(at,length)
        }
    }
    unpack <- function(entry) {
        seek(f,entry[1],"start")
        payload <- memDecompress(readBin(f,raw(),entry[2]),type="gzip")
        n <- length(payload)%/%32L
        stopifnot(n*32L==length(payload))
        # Four 32-bit integers then four IEEE single-precision fields.
        flags <- matrix(readBin(payload,integer(),n*8L,size=4L,endian="little"),nrow=8L)
        scores <- matrix(readBin(payload,numeric(),n*8L,size=4L,endian="little"),nrow=8L)
        data.table(chrom=chromosome[flags[1,]+1L],start=flags[2,],end=flags[3,],
                   valid=flags[4,],area=scores[7,])
    }
    rows <- rbindlist(lapply(parts,unpack))
    # The adult RING1B writer counts compressed blocks in its index.
    # The other supplied writers record the number of uncompressed rows.
    seek(f,data,"start")
    stated <- read32()
    stopifnot(stated==n_records,stated %in% c(length(parts),nrow(rows)),
              all(rows$end>rows$start),all(is.finite(rows$area)))
    list(span=span,next_span=next_span,rows=rows)
}

# Integrate [start,end) in one chromosome. Native records carry values.
# Zoom records carry totals. For a partly covered summary bin multiply
# both its signal and its valid-base count by the same overlap fraction.
mean_at_arms <- function(arms,record,summary_layer=FALSE) {
    stopifnot(all(arms$end>arms$start),all(record$end>record$start),
              all(tail(record$start,-1L)>=head(record$end,-1L)))
    first <- findInterval(arms$start,record$end)+1L
    last <- findInterval(arms$end,record$start,left.open=TRUE)
    counts <- last-first+1L
    if (any(counts<=0L)) { print(arms[counts<=0L][1]); stop("Unmeasured adult anchor") }
    i <- rep.int(seq_len(nrow(arms)),counts)
    j <- sequence(counts,from=first)
    bp <- pmin(record$end[j],arms$end[i])-pmax(record$start[j],arms$start[i])
    stopifnot(all(bp>0))
    if (summary_layer) {
        fraction <- bp/(record$end[j]-record$start[j])
        area <- fraction*record$area[j]
        bases <- fraction*record$valid[j]
    } else {
        area <- bp*record$value[j]
        bases <- bp
    }
    totals <- rowsum(cbind(area,bases),i,reorder=FALSE)
    data.table(signal=totals[,1]/totals[,2],area=totals[,1],bases=totals[,2])
}
