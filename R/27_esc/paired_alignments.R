# 27_esc/paired_alignments.R
# Preserve numeric spot IDs through each alignment. The Bowtie 1 build
# writes two unmapped records when suppressing a multimapping pair,
# even with --no-unal. Their presence is evidence of a competing hit.

mapper_flags <- c("--chunkmbs","1024","-m","1","--best","-S","--no-unal","-q",
                  "-I","10","-X","1000","-p","1","--seed","1")
alternative_flags <- c("-p","1","--very-sensitive","-I","10","-X","1000","--seed","1")
mouse_contigs <- paste0("chr",c(1:19,"X","Y","M"))
sha_file <- function(path) digest::digest(file=path,algo="sha256",serialize=FALSE)

# Decode one SAM chunk. A proper pair contributes one interval from the
# leftmost aligned base through the furthest reference-consuming CIGAR
# operation. The read-1 orientation need not determine which end is left.
pair_sam <- function(lines,species,strict=TRUE) {
  stopifnot(length(lines)%%2L==0L)
  parts <- tstrsplit(lines,"\t",fixed=TRUE,keep=c(1L:9L))
  flags <- as.integer(parts[[2L]])
  first <- seq.int(1L,length(lines),by=2L)
  swap <- bitwAnd(flags[first],128L)!=0L
  i <- first+as.integer(swap)
  j <- first+as.integer(!swap)
  good <- parts[[1L]][i]==parts[[1L]][j] & bitwAnd(flags[i],64L)>0L & bitwAnd(flags[j],128L)>0L &
          bitwAnd(bitwOr(flags[i],flags[j]),256L+2048L)==0L
  if (!all(good)) stop("Discordant mate records ",lines[i[which(!good)[1L]]])
  id <- as.integer(parts[[1L]][i])
  stopifnot(all(id>0L))
  ref <- parts[[3L]]
  refmate <- parts[[7L]]
  pos <- as.integer(parts[[4L]])-1L
  mate_pos <- as.integer(parts[[8L]])-1L
  reverse <- bitwAnd(flags,16L)>0L
  quality <- as.integer(parts[[5L]])
  aligned <- bitwAnd(flags,4L)==0L
  reported <- bitwAnd(flags,2L)>0L
  proper <- reported[i] & reported[j]
  nt <- as.integer(!aligned[i])+as.integer(!aligned[j])
  if (strict && any(!proper & nt!=2L)) stop("Mixed alignment among Bowtie 1 records")
  if (any(proper)) {
    matched <- (ref[i]==ref[j] & (refmate[i]=="=" | refmate[i]==ref[j]) &
                (refmate[j]=="=" | refmate[j]==ref[i]) & mate_pos[i]==pos[j] & mate_pos[j]==pos[i])
    if (!all(matched[proper])) stop("Unmatched coordinates for spot ",id[which(proper & !matched)[1L]])
  }
  lengths <- GenomicAlignments::cigarWidthAlongReferenceSpace(parts[[6L]])
  left <- pmin(pos[i],pos[j])
  span <- pmax(pos[i]+lengths[i],pos[j]+lengths[j])-left
  ch <- if (species=="fly") rep(24L,length(id)) else match(ref[i],mouse_contigs,nomatch=23L)
  tlen <- abs(as.integer(parts[[9L]]))
  disagree <- proper & (tlen[i]!=span | tlen[j]!=span)
  stopifnot(all(span[proper]>0L & span[proper]<=65535L & left[proper]>=0L))
  nm <- integer(length(lines))
  valid <- c(i[proper],j[proper])
  nm[valid] <- as.integer(sub("^.*\tNM:i:([0-9]+).*$","\\1",lines[valid]))
  stopifnot(!anyNA(nm))
  data.table(spot=id,proper=proper,unmapped=nt,mq=pmin(quality[i],quality[j]),
      nm=fifelse(proper,nm[i]+nm[j],-1L),ch=fifelse(proper,ch,0L),
      left=fifelse(proper,left,0L),span=fifelse(proper,as.integer(span),0L),
      forward=as.integer(proper & !reverse[i]),disagree_tlen=disagree,
      locus=fifelse(proper,paste(ref[i],pos[i],pos[j],reverse[i],reverse[j],sep="|"),NA_character_))
}

# Mate records remain adjacent even when the two reads are reversed.
# Use chunks of even size after consuming the entire SAM header.
read_alignment <- function(path,species,strict=TRUE) {
  con <- file(path,open="r")
  on.exit(close(con))
  header <- character()
  repeat {
    line <- readLines(con,n=1L,warn=FALSE)
    if (!length(line) || !startsWith(line,"@")) break
    header <- c(header,line)
  }
  contigs <- grep("^@SQ",header,value=TRUE)
  stopifnot(length(contigs)==if (species=="fly") 1870L else 66L)
  result <- list()
  chunk <- c(line,readLines(con,n=99999L))
  while(length(chunk)) {
    result[[length(result)+1L]] <- pair_sam(chunk,species,strict)
    chunk <- readLines(con,n=100000L)
  }
  pairs <- rbindlist(result)
  if (anyDuplicated(pairs$spot)) stop("Repeated spot ",pairs$spot[anyDuplicated(pairs$spot)])
  pairs
}

# The compact records stored before cross-species reconciliation have
# twelve little-endian bytes per pair. The final two bytes record the
# reference code and whether read 1 is on the forward strand.
compact_fields <- c("spot","left","span","ch","forward")
compact_bytes <- function(records) {
  stopifnot(all(records$span<=65535L))
  part <- function(x,size) matrix(writeBin(as.integer(x),raw(),size=size,endian="little"),nrow=size)
  as.raw(rbind(part(records$spot,4L),part(records$left,4L),part(records$span,2L),
               as.raw(records$ch),as.raw(records$forward)))
}
read_compact <- function(path) {
  n <- file.size(path)/12
  stopifnot(n==floor(n))
  bytes <- matrix(readBin(path,what="raw",n=12*n),nrow=12L)
  take <- function(rows,size) readBin(as.raw(bytes[rows,,drop=FALSE]),"integer",size=size,
                                     n=n,signed=size==4L,endian="little")
  data.table(spot=take(1:4,4L),left=take(5:8,4L),span=take(9:10,2L),
             ch=as.integer(bytes[11L,]),forward=as.integer(bytes[12L,]))
}

# Verify the three mutually exclusive mapper tallies. A unique alignment
# in only one species remains eligible only when the other failed entirely.
check_mapper_counts <- function(log,points,n) {
  text <- readLines(log)
  count <- function(field) {
    x <- text[startsWith(text,field)]
    stopifnot(length(x)==1L)
    as.integer(sub(".*: +([0-9]+).*","\\1",x))
  }
  mapped <- count("# reads with at least one reported alignment")
  excluded <- count("# reads with alignments suppressed due to -m")
  failed <- count("# reads that failed to align")
  stopifnot(count("# reads processed")==n,n==mapped+excluded+failed,
            mapped==sum(points$proper),excluded==sum(points$unmapped==2L))
  data.table(number=n,mapped,suppressed=excluded,unaligned=failed,
             disagree_tlen=sum(points$disagree_tlen))
}
