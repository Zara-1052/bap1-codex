# 67_snp_blocks/mismatch_depth.R
# Count eligible aligned query bases per read, then assign each base
# comparison indicated by the MD tag. In an MD tag numbers denote
# matches, single letters denote substitutions, and ^ denotes a deletion.
count_mismatch_batch <- function(stream,record,rows,trim=3L,quality=30L) {
  x <- record_bases(stream,rows)
  md <- mismatch_tags(stream,rows)
  if (anyNA(md)) stop("Missing MD at record ",rows[which(is.na(md))[1L]])
  op <- x$op
  n <- length(rows)
  read <- rep(seq_len(n),x$per_read)
  aligned <- op %in% c(0L,7L,8L)
  query_length <- x$length*as.integer(aligned | op %in% c(1L,4L))
  reference_length <- x$length*as.integer(aligned | op==2L)
  first <- cumsum(x$per_read)-x$per_read+1L
  query <- cumsum(query_length)-query_length
  ref <- cumsum(reference_length)-reference_length
  stopifnot(length(x$sequence)==sum(query_length))
  read_start <- query[first]
  read_end <- read_start+record$width[rows]
  # For each aligned CIGAR operation, trim only the original two read
  # ends. An internal insertion or soft clip contributes no aligned base.
  begin <- pmax(query,read_start[read]+trim)
  finish <- pmin(query+query_length,read_end[read]-trim)
  active <- aligned & begin<finish
  eligible <- x$quality>=as.raw(quality) & x$sequence!=charToRaw("N")
  cumulative <- c(0L,cumsum(eligible))
  values <- integer(length(op))
  values[active] <- cumulative[finish[active]+1L]-cumulative[begin[active]+1L]
  bases <- rowsum(values,read,reorder=FALSE)[,1]
  # Locate mismatches in the MD coordinate system, then map each back
  # to its exact query base. Reference skips and insertions are absent
  # from the MD coordinate. A deletion consumes the MD axis only.
  altered <- which(grepl("[A-Z]",md))
  if (!length(altered)) return(list(bases=bases,mism=integer(n)))
  fields <- strsplit(md[altered],"(?<=[0-9])(?=[A-Z^])|(?<=[A-Z])(?=[0-9])",perl=TRUE)
  words <- unlist(fields,use.names=FALSE)
  kind <- startsWith(words,"^")
  numbers <- grepl("^[0-9]+$",words)
  len <- rep(1L,length(words))
  len[numbers] <- as.integer(words[numbers])
  len[kind] <- nchar(words[kind])-1L
  offsets <- cumsum(len)-len
  start_md <- cumsum(lengths(fields))-lengths(fields)+1L
  token <- which(!(kind | numbers))
  which_md <- rep(seq_along(fields),lengths(fields))[token]
  id <- altered[which_md]
  reference <- ref[first[id]]+offsets[token]-offsets[start_md[which_md]]
  at <- which(reference_length>0L)
  block <- at[findInterval(reference,ref[at])]
  stopifnot(all(aligned[block]),all(read[block]==id))
  offset <- query[block]+reference-ref[block]
  passing <- offset>=read_start[id]+trim & offset<read_end[id]-trim & eligible[offset+1L]
  mismatches <- tabulate(id[passing],nbins=n)
  stopifnot(all(mismatches<=bases))
  list(bases=bases,mism=mismatches)
}

# The test unit is the starting megabase of the READ, even for a read
# crossing a boundary. Overlapping mates both contribute in this analysis.
count_mismatch_library <- function(row,chromosomes,size,batch=60000L) {
  stream <- open_alignment(row$bam)
  reference <- attr(stream,"reference")
  offset <- cumsum(size)-size
  lookup <- match(reference,chromosomes)
  data <- data.frame(chrom=rep(chromosomes,size),mb=sequence(size)-1L,
                     bases=0,mism=0)
  used <- no_proper <- 0
  repeat {
    d <- next_records(stream,batch)
    if (!length(d$flag)) break
    chrom <- lookup[ifelse(d$tid>=0L,d$tid+1L,NA_integer_)]
    selected <- which(!is.na(chrom) & bitwAnd(d$flag,2308L)==0L & d$mapq>=30L)
    if (!length(selected)) next
    used <- used+length(selected)
    no_proper <- no_proper+sum(bitwAnd(d$flag[selected],2L)==0L)
    index <- offset[chrom[selected]]+d$start[selected]%/%1000000L+1L
    result <- count_mismatch_batch(stream,d,selected)
    totals <- rowsum(cbind(result$bases,result$mism),index,reorder=FALSE)
    i <- as.integer(rownames(totals))
    data$bases[i] <- data$bases[i]+totals[,1]
    data$mism[i] <- data$mism[i]+totals[,2]
  }
  cat(row$lib,used,"eligible reads,",sum(data$mism),"mismatches\n")
  list(values=data,summary=data.frame(lib=row$lib,reads=used,not_proper=no_proper,
                         bases=sum(data$bases),mism=sum(data$mism)))
}
