# 59_cerebellar_dnmt/converted_fragments.R
# The positions use offsets on the reference strand selected by
# the converted seeds. Include the next base at the fragment's right
# edge to distinguish a terminal CG from a CH observation.
source("59_cerebellar_dnmt/protected_seeds.R")
fragment_context <- function(positions,fasta=NULL,template=NULL) {
  n <- nrow(positions)
  if (n==0L) return(character())
  reverse <- positions$strand==1L
  left <- ifelse(reverse,positions$contig_length-positions$end,positions$start+1L)
  right <- ifelse(reverse,positions$contig_length-positions$start,positions$end+1L)
  if (is.null(template)) {
    regions <- GenomicRanges::GRanges(positions$chrom,IRanges::IRanges(start=left,end=right))
    sequence <- as.character(Rsamtools::scanFa(Rsamtools::FaFile(fasta),param=regions))
  } else sequence <- substring(template,left,right)
  if (any(reverse)) sequence[reverse] <- reverse_sequence(sequence[reverse])
  stopifnot(all(nchar(sequence)==positions$end-positions$start+1L))
  unname(sequence)
}
letters_in <- function(sequence) strsplit(sequence,"",fixed=TRUE)[[1]]
# A converted C is allowed to appear as T. Unknown reference bases
# disqualify the placement even if the sequenced base is also unknown.
unexpected_bases <- function(reference,read) {
  if (!all(reference %in% c("A","C","G","T"))) return(5L)
  sum(read!=reference & !(reference=="C" & read=="T"))
}
# Consecutive refers to successive reference CH positions within
# a mate, independent of intervening non-CH bases and base quality.
protected_run <- function(ref,observed,indices) {
  here <- ref[indices]=="C" & ref[indices+1L]!="G"
  runs <- rle(observed[here]=="C")
  max(c(0L,runs$lengths[runs$values]))
}
# Read 2 is reverse complemented, including its quality order.
# Choose the better-supported base on overlaps, mate 1 on ties.
fragment_calls <- function(pair,at,sequence,quality=minimum_quality) {
  ref <- letters_in(sequence)
  first <- letters_in(pair$r1)
  second <- chartr("ACGT","TGCA",rev(letters_in(pair$r2)))
  width <- at$end-at$start
  a <- seq_along(first)
  b <- width-length(second)+seq_along(second)
  errors <- c(unexpected_bases(ref[a],first),unexpected_bases(ref[b],second))
  if (max(errors)>4L) return(list(errors=errors,aligned=FALSE))
  run <- max(protected_run(ref,first,a),protected_run(ref,second,b))
  observed <- rep(NA_character_,width)
  phred <- rep(-1L,width)
  observed[b] <- second
  phred[b] <- rev(utf8ToInt(pair$q2))-33L
  q1 <- utf8ToInt(pair$q1)-33L
  use_first <- q1>=phred[a]
  observed[a[use_first]] <- first[use_first]
  phred[a[use_first]] <- q1[use_first]
  measured <- which(ref[seq_len(width)]=="C" & observed %in% c("C","T"))
  ch <- measured[ref[measured+1L] %in% c("A","C","T")]
  cg <- measured[ref[measured+1L]=="G" & phred[measured]>=quality]
  protected <- sum(observed[ch]=="C")
  flag <- if (run>=3L) 3L else if (protected>=3L) 2L else as.integer(protected>0L)
  # Reference position is always the zero-based forward C. On the
  # reverse strand subtract two for the dyad, including the other G.
  position <- at$start+cg-1L
  if (at$strand==1L) position <- at$contig_length-position-2L
  calls <- data.frame(chrom=rep(at$chrom,length(cg)),pos=position,strand=rep(at$strand,length(cg)),
              m=as.integer(observed[cg]=="C"),filter=rep(flag,length(cg)),fragment=rep(pair$fragment,length(cg)))
  list(errors=errors,aligned=TRUE,filter=flag,ch=length(ch),mch=protected,run=run,calls=calls)
}
# Deduplicate by contig, strand and both outer endpoints. A failed
# alignment cannot preempt a later acceptable pair with the same ends.
# A shared environment per run preserves the first hit across chunks.
call_fragments <- function(pairs,at,fasta=NULL,template=NULL,seen=new.env(parent=emptyenv())) {
  stopifnot(identical(pairs$run,at$run),all(pairs$fragment==at$fragment),length(unique(pairs$run))==1L)
  allowed <- which(at$consistent)
  context <- fragment_context(at[allowed,],fasta,template)
  quality <- at
  quality$errors1 <- quality$errors2 <- quality$filter <- quality$ch <- quality$mch <- quality$run_length <- NA_integer_
  quality$aligned <- quality$distinct <- FALSE
  values <- list()
  for (k in seq_along(allowed)) {
    i <- allowed[k]
    p <- at[i,]
    outcome <- fragment_calls(pairs[i,],p,context[k])
    quality$errors1[i] <- outcome$errors[1]
    quality$errors2[i] <- outcome$errors[2]
    if (!outcome$aligned) next
    quality$aligned[i] <- TRUE
    key <- paste(p$chrom,p$strand,p$start,p$end)
    if (exists(key,envir=seen,inherits=FALSE)) next
    assign(key,TRUE,envir=seen)
    quality$distinct[i] <- TRUE
    quality$filter[i] <- outcome$filter
    quality$ch[i] <- outcome$ch
    quality$mch[i] <- outcome$mch
    quality$run_length[i] <- outcome$run
    values[[length(values)+1L]] <- outcome$calls
  }
  calls <- dplyr::bind_rows(values)
  if (!nrow(calls)) calls <- data.frame(chrom=character(),pos=integer(),strand=integer(),m=integer(),
                                         filter=integer(),fragment=integer())
  qc <- dplyr::bind_rows(lapply(0:3,function(flag) {
    index <- which(quality$filter==flag)
    data.frame(run=pairs$run[1],pairs=nrow(pairs),bases=sum(nchar(pairs$r1)+nchar(pairs$r2)),
      seeds=sum(quality$seeded),unique_both=sum(quality$unique_both),consistent=sum(quality$consistent),
      aligned=sum(quality$aligned),distinct=sum(quality$distinct),filter=flag,fragments=length(index),
      cg=sum(calls$filter==flag),mcg=sum(calls$m[calls$filter==flag]),
      ch=sum(quality$ch[index]),mch=sum(quality$mch[index]))
  }))
  stopifnot(sum(qc$fragments)==sum(quality$distinct),!anyDuplicated(calls[c("fragment","pos")]))
  list(pairs=quality,counts=qc,calls=calls)
}
