# 69_strand_index/paired_placements.R
# The SRA toolkit is only the decoder. Each tabular record
# contains one spot ID, concatenated reads, then Phred+33 strings.
# Both input lengths use the same internal 64 cycles per mate.
source("69_strand_index/read_placements.R")
decode_spots <- function(lines,cycles,first) {
  stopifnot(cycles %in% c(76L,151L))
  fields <- strsplit(lines,"\t",fixed=TRUE)
  stopifnot(all(lengths(fields)==3L))
  ids <- as.integer(vapply(fields,"[[","",1L))
  seq <- vapply(fields,"[[","",2L)
  qual <- vapply(fields,"[[","",3L)
  if (any(ids!=first+seq_along(ids)-1L | nchar(seq)!=2L*cycles | nchar(qual)!=2L*cycles))
    stop("Nonconsecutive or wrong-length paired records starting at ",first)
  data.frame(spot=ids,a=substr(seq,1L,cycles),b=substr(seq,cycles+1L,2L*cycles),
             qa=substr(qual,1L,cycles),qb=substr(qual,cycles+1L,2L*cycles))
}

# The first TKO BS run was decoded as paired FASTQ. The read ID
# can end in .1 or /1 with the same convention for its partner.
decode_spot_fastq <- function(lines,cycles,first,run) {
  stopifnot(length(lines)%%8L==0L)
  rows <- matrix(lines,ncol=8L,byrow=TRUE)
  id <- first+seq_len(nrow(rows))-1L
  for (mate in 1:2) {
    name <- sub(" .*","",rows[,4L*mate-3L])
    expected <- paste0("@",run,".",id,".",mate)
    stopifnot(all(sub("/([12])$",".\\1",name)==expected),all(startsWith(rows[,4L*mate-1L],"+")),
              all(nchar(rows[,4L*mate-2L])==cycles),all(nchar(rows[,4L*mate])==cycles))
  }
  data.frame(spot=id,a=rows[,2],b=rows[,6],qa=rows[,4],qb=rows[,8])
}

# Return the oriented, zero-based interval [start,stop) as DNA.
# Explicitly reverse the complement for reverse genomic matches.
oriented_reference <- function(sequence,start,stop,strand) {
  i <- (start+1L):stop
  if (strand==0L) return(rawToChar(sequence[i]))
  chartr("ACGT","TGCA",rawToChar(sequence[length(sequence)+1L-i]))
}

# A second end is usable only when its internal converted 24-mer
# occurs exactly once in the allowed neighborhood. Look for overlaps
# when ruling out a second occurrence. Zero means no partner.
mate_length <- function(sequence,strand,start,mate,other) {
  key <- chartr("C","T",substr(other,21L,44L))
  if (grepl("N",key,fixed=TRUE)) return(0L)
  displacement <- if (mate==1L) c(-6L,920L) else c(-920L,6L)
  left <- max(0L,start+displacement[1]+20L)
  right <- min(length(sequence)-24L,start+displacement[2]+20L)
  if (left>right) return(0L)
  target <- chartr("C","T",oriented_reference(sequence,left,right+24L,strand))
  hit <- as.integer(regexpr(key,target,fixed=TRUE))
  if (hit<0L || grepl(key,substring(target,hit+1L),fixed=TRUE)) return(0L)
  other_start <- left+hit-1L-20L
  delta <- other_start-start
  80L+if (mate==1L) delta else -delta
}

# Map a block of pairs and return all exact 64-base alignments
# before deduplication. Mode Q20 selects the historical event track.
# With threshold=0, retain the actual Phred score for a later check.
paired_events <- function(reads,total_spots,genome,index,threshold=20L) {
  sequence <- list(substr(reads$a,7L,70L),
       chartr("ACGT","TGCA",stringi::stri_reverse(substr(reads$b,11L,74L))))
  qualities <- list(substr(reads$qa,7L,70L),stringi::stri_reverse(substr(reads$qb,11L,74L)))
  calls <- diagnostics <- list()
  for (mate in 1:2) {
    bases <- charToRaw(paste0(sequence[[mate]],collapse=""))
    quality <- charToRaw(paste0(qualities[[mate]],collapse=""))
    clear <- !grepl("N",sequence[[mate]],fixed=TRUE)
    hits <- centered_hits(bases,64L,0L,index)
    phred <- as.integer(quality[(hits$local-1L)*64L+hits$offset+1L])-33L
    keep <- clear[hits$local] & phred>=threshold
    hits$phred <- phred
    hits <- hits[keep, ]
    # Exclude any placement for which one of the 64 bases would
    # fall outside the major chromosome.
    length_chr <- lengths(genome)[hits$chr]
    mid <- ifelse(hits$strand==1L,length_chr-hits$pos-2L,hits$pos)
    start <- mid-hits$offset
    inside <- which(start>=0L & start+64L<=length_chr)
    selected <- hits[inside, ]
    selected$start <- start[inside]
    valid <- check_internal(selected,bases,genome,64L,0L)$strict
    accepted <- selected[valid, ]
    key <- c("local","chr","strand","start")
    unique_reads <- accepted[!duplicated(accepted[key]), ]
    stopifnot(!anyDuplicated(unique_reads$local))
    insert <- vapply(seq_len(nrow(unique_reads)),function(j) {
      x <- unique_reads[j, ]
      mate_length(genome[[x$chr]],x$strand,x$start,mate,sequence[[3L-mate]][x$local])
    },0L)
    stopifnot(all(insert==0L | (insert>=74L & insert<=1000L)))
    span <- insert[match(accepted$local,unique_reads$local)]
    spot <- reads$spot[accepted$local]
    calls[[mate]] <- data.frame(spot,chr=accepted$chr,position=accepted$pos,strand=accepted$strand,
          mate=rep(mate,length(spot)),offset=accepted$offset-19L,insert=span,
          block=as.integer(floor((spot-1)*16/total_spots)),retained=accepted$y,
          phred=if (threshold==0L) accepted$phred else integer(length(spot)))
    diagnostics[[mate]] <- data.frame(mate,spots=nrow(reads),no_N=sum(clear),centered=nrow(hits),
          exact=length(spot),paired=sum(span>0L))
  }
  result <- do.call(rbind,calls)
  list(events=result[order(result$spot,result$mate,result$offset), ],summary=do.call(rbind,diagnostics))
}

# Serialize using four 16-bit words. Write in the same paired-read
# order in which the fragment checks were made. No quality or
# allele bit participates in the decision to remove duplicates.
event_bytes <- function(x) {
  stopifnot(all(x$offset %in% 0:24),all(x$block %in% 0:15),all(x$phred %in% 0:93))
  low <- x$phred+1024L*x$retained+2048L*x$block+32768L*(x$insert%%2L)
  high <- x$insert%/%2L+512L*x$offset+16384L*(x$mate-1L)+32768L*x$strand
  limbs <- rbind(low,high,x$position%%65536L,x$position%/%65536L)
  as.raw(rbind(as.vector(limbs)%%256L,as.vector(limbs)%/%256L))
}
