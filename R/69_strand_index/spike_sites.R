# 69_strand_index/spike_sites.R
# The FASTA has three Ns before the first annotated base and three
# after the last. The annotation's positions are one-based including
# that padding. The inner 30 bases after conversion identify the strand.
control_sequences <- function(directory) {
  text <- readLines(file.path(directory,"oxBS_controls-v1.0.fa"))
  i <- grep("^>",text)
  sequences <- setNames(substr(text[i+1],4,63),substring(text[i],2))
  annotations <- read.delim(file.path(directory,"oxBS_controls-v1.0.txt"),na.strings=c("","NA"))
  stopifnot(all(nchar(sequences)==60L))
  targets <- labels <- excluded <- list()
  for (id in sort(names(sequences),method="radix")) {
    a <- annotations[annotations$sequence_name==id, ]
    s <- sequences[[id]]
    stopifnot(identical(a$base_position,4:63))
    a$fasta <- strsplit(s,"",fixed=TRUE)[[1]]
    a$disagrees <- a$fasta!=toupper(a$base_iupac)
    # SQfC was excluded as a whole in the original control library.
    # Preserve its inconsistent fields rather than relabel another base.
    if (id=="SQfC") {
      excluded[[id]] <- a
      next
    }
    stopifnot(!any(a$disagrees))
    for (sign in c("+","-")) {
      reverse <- sign=="-"
      template <- if (reverse) chartr("ACGT","TGCA",stringi::stri_reverse(s)) else s
      select <- which(endsWith(a$short_description,sign))
      pos <- a$base_position[select]-4L
      if (reverse) pos <- 59L-pos
      stopifnot(all(substring(template,pos+1L,pos+1L)=="C"),sum(strsplit(template,"")[[1]]=="C")==length(pos))
      key <- paste0(id,sign)
      targets[[key]] <- data.frame(sequence=id,strand=sign,template,
              converted=chartr("C","T",substr(template,16L,45L)))
      labels[[key]] <- data.frame(sequence=id,strand=sign,offset=pos,
         state=sub("[+-]$","",a$short_description[select]),cg=substring(template,pos+1L,pos+2L)=="CG")
    }
  }
  targets <- dplyr::bind_rows(targets)
  stopifnot(!anyDuplicated(targets$converted))
  list(templates=targets,labels=dplyr::bind_rows(labels),excluded=dplyr::bind_rows(excluded))
}

# Match before inspecting the modified sites. A read may start a
# few cycles before or after the template. Count each available
# label independently and preserve the actual sequence shift.
spike_matches <- function(reads,templates) {
  text <- chartr("C","T",reads$sequence)
  where <- regexpr(paste(templates$converted,collapse="|"),text,perl=TRUE)
  use <- which(where>0)
  if (!length(use)) return(NULL)
  keys <- substring(text[use],where[use],where[use]+29L)
  j <- match(keys,templates$converted)
  stopifnot(!anyNA(j))
  data.frame(templates[j,c("sequence","strand")],spot=reads$spot[use],start=where[use]-16L,
             bases=reads$sequence[use],quality=reads$quality[use],row.names=NULL)
}
spike_observations <- function(matches,labels) {
  pairs <- merge(matches,labels,by=c("sequence","strand"),sort=FALSE)
  cycle <- pairs$offset+pairs$start
  keep <- which(cycle>=0L & cycle<76L)
  j <- cycle[keep]+1L
  b <- substring(pairs$bases[keep],j,j)
  q <- utf8ToInt(paste0(substring(pairs$quality[keep],j,j),collapse=""))-33L
  ok <- b %in% c("C","T")
  selected <- keep[ok]
  result <- pairs[selected,c("sequence","strand","spot","start","offset","state","cg")]
  result$C <- as.integer(b[ok]=="C")
  result$phred <- q[ok]
  result$high <- cycle[selected]>=6L & cycle[selected]<70L & q[ok]>=20L
  result
}
