# 50_assay_controls/read_calls.R
# Read the original BAM in file order, including alignments on both
# strands. No region index is used. The MM tags remain undecoded here.
read_control_alignments <- function(path,bases) {
  lengths <- Rsamtools::scanBamHeader(path)[[1]]$targets
  stopifnot(lengths["pUC19"]==bases)
  fields <- c("rname","flag","pos","qwidth","seq","cigar")
  param <- Rsamtools::ScanBamParam(what=fields,tag="MM",reverseComplement=FALSE)
  bam <- Rsamtools::scanBam(path,param=param)[[1]]
  i <- which(bam$rname=="pUC19")
  stopifnot(all(bam$flag[i] %in% c(0,16)))
  data.frame(start=bam$pos[i]-1L,reverse=bam$flag[i]==16L,width=bam$qwidth[i],
             seq=as.character(bam$seq[i]),cigar=bam$cigar[i],tag=bam$tag$MM[i])
}

# A number in an MM group skips that many unreported occurrences of
# the canonical C after the previous call. On the reverse strand the
# file stores the matching sequence, so count G bases from the right.
# Return one state code per query base. Here 0 means no modification.
decode_states <- function(bases,reverse,tag) {
  cytosines <- if (reverse) rev(which(bases=="G")) else which(bases=="C")
  groups <- strsplit(tag,";",fixed=TRUE)[[1]]
  state <- integer(length(bases))
  for (entry in groups) {
    parts <- strsplit(entry,",",fixed=TRUE)[[1]]
    code <- match(parts[1],c("C+m.","C+h.","C+C?"))
    if (is.na(code)) stop("Unexpected MM category ",parts[1])
    if (length(parts)==1) next
    slots <- cumsum(as.integer(parts[-1])+1L)
    position <- cytosines[slots]
    if (anyNA(position) || any(state[position]!=0L)) stop("Invalid or duplicated cytosine assignment")
    state[position] <- code
  }
  state
}

# Map matched bases in the query to half-open reference coordinates.
# An insertion uses query only. Deletions and skips use reference only.
# Neither contributes a callable base. Unaligned soft clips can supply
# evidence for the same junction at a particular control coordinate.
aligned_calls <- function(row,operators,lengths,plus) {
  operations <- rep(operators,lengths)
  stopifnot(all(operators %in% c("S","M","I","D","N","X","=")))
  query <- operations %in% c("M","=","X","I","S")
  ref <- operations %in% c("M","=","X","D","N")
  both <- query & ref
  q <- cumsum(query)[both]
  r <- row$start+cumsum(ref)[both]-1L
  bases <- strsplit(row$seq,"",fixed=TRUE)[[1]]
  stopifnot(length(bases)==row$width,sum(query)==row$width)
  state <- decode_states(bases,row$reverse,row$tag)
  alignable <- if (row$reverse) bases[q]=="G" else bases[q]=="C"
  use <- (r-as.integer(row$reverse)) %in% plus & alignable
  bases_called <- r[use]
  class <- state[q[use]]
  left <- if (operators[1]=="S") lengths[1] else 0L
  right <- if (tail(operators,1)=="S") tail(lengths,1) else 0L
  list(pos=bases_called,state=class,left=left,right=right,end=row$start+sum(ref))
}

# Export a digest only. The same boundary and the same adjacent
# sequence are different observations. Compare both at seven lengths.
clip_digest <- function(sequence) digest::digest(sequence,algo="sha256",serialize=FALSE)
clip_support <- function(sequence,side,size) {
  n <- nchar(sequence)
  term <- if (side=="left") substring(sequence,n-size+1,n) else substr(sequence,1,size)
  unname(vapply(term,clip_digest,""))
}
