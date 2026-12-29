# 54_tissue/control_placements.R
# Assign an oriented start from up to three unique C/T-equivalent
# 29-mers. A conflicting placement disqualifies the mate.
control_reference <- function(fasta) {
  records <- readLines(fasta)
  from <- which(startsWith(records,">"))
  until <- c(from[-1],length(records)+1L)-1L
  name <- sub(" .*","",substring(records[from],2L))
  sequences <- vapply(seq_along(from),function(i)
    toupper(paste0(records[(from[i]+1L):until[i]],collapse="")),"")
  keep <- match(c("phage_lambda","plasmid_puc19c"),name)
  stopifnot(all(nchar(sequences[keep])==c(48502L,2686L)))
  bases <- sequences[rep(keep,each=2L)]
  bases[c(2,4)] <- reverse_bases(sequences[keep])
  data.frame(name=rep(name[keep],each=2L),reverse=rep(0:1,2),circular=rep(c(FALSE,TRUE),each=2L),
             n=nchar(bases),bases=bases)
}
reverse_bases <- function(s) {
  chartr("ACGT","TGCA",stringi::stri_reverse(s))
}
control_index <- function(ref) {
  strands <- lapply(seq_len(nrow(ref)),function(i) {
    s <- ref$bases[i]
    if (ref$circular[i]) s <- paste0(s,substr(s,1,28))
    from <- seq_len(nchar(s)-28L)
    word <- chartr("C","T",substring(s,from,from+28L))
    data.frame(word,strand=i,start=from-1L)
  })
  index <- do.call(rbind,strands)
  unique <- !duplicated(index$word) & !duplicated(index$word,fromLast=TRUE)
  index[unique & !grepl("[^AGT]",index$word), ]
}
place_control_mate <- function(bases,ref,seeds,mate) {
  selected <- data.frame(strand=rep(NA_integer_,length(bases)),start=NA_integer_)
  conflict <- rep(FALSE,length(bases))
  offsets <- c(10L,48L,86L)
  if (mate==2) offsets <- 151L-29L-offsets
  for (offset in offsets) {
    word <- chartr("C","T",substr(bases,offset+1L,offset+29L))
    hit <- match(word,seeds$word)
    strand <- seeds$strand[hit]
    start <- seeds$start[hit]-offset
    circular <- which(ref$circular[strand])
    start[circular] <- start[circular] %% ref$n[strand[circular]]
    valid <- !is.na(hit)
    conflict <- conflict | (valid & !is.na(selected$strand) &
                        (selected$strand!=strand | selected$start!=start))
    selected$strand[valid] <- strand[valid]
    selected$start[valid] <- start[valid]
  }
  selected[conflict, ] <- NA_integer_
  selected
}

# Return every candidate, including rejected pairs. The quality and
# edge filters will be applied later. Keep overlapping observations now.
match_controls <- function(reads,ref,seeds) {
  first <- place_control_mate(reads$a,ref,seeds,1)
  second <- place_control_mate(reverse_bases(reads$b),ref,seeds,2)
  i <- first$strand
  len <- second$start-first$start+151L
  circ <- which(ref$circular[i])
  len[circ] <- len[circ] %% ref$n[i[circ]]
  same <- !is.na(i) & !is.na(second$strand) & i==second$strand
  valid <- same & len>=90L & len<=950L &
       (ref$circular[i] | (first$start>=0L & first$start+len<=ref$n[i]))
  data.frame(spot=reads$spot,first=i,second=second$strand,start=first$start,length=len,
             compatible=valid,errors=NA_integer_,accepted=FALSE)
}

# Align fragment ends by cycle. R2 observes G/A at a C/T position.
# Complementing its bases leaves the original cycle order and quality
# scores untouched. Count incompatibilities only inside both 9 bp margins.
call_control_bases <- function(reads,fragments,ref) {
  included <- which(fragments$compatible)
  h <- fragments[included, ]
  if (!nrow(h)) return(list(fragments=fragments,calls=data.frame()))
  n <- ref$n[h$first]
  offset <- matrix(rep(0:150,each=nrow(h)),nrow(h))
  cycle <- cbind(offset,offset)
  offset <- cbind(offset,h$length-1L-offset)
  position <- (h$start+offset) %% n
  reference <- utf8ToInt(paste0(ref$bases,collapse=""))
  before <- c(0L,cumsum(ref$n))[h$first]
  lookup <- function(p) matrix(reference[before+p+1L],nrow(h))
  base <- lookup(position)
  following <- lookup((position+1L) %% n)
  as_codes <- function(x) matrix(utf8ToInt(paste0(x,collapse="")),nrow(h),302L,byrow=TRUE)
  observed <- as_codes(paste0(reads$a[included],chartr("ACGT","TGCA",reads$b[included])))
  quality <- as_codes(paste0(reads$qa[included],reads$qb[included]))-33L
  C <- utf8ToInt("C")
  Tbase <- utf8ToInt("T")
  compatible <- base==observed | (base==C & observed==Tbase)
  interior <- cycle>=9L & cycle<142L & cycle<h$length-9L
  errors <- rowSums(interior & !compatible)
  fragments$errors[included] <- errors
  fragments$accepted[included] <- errors<=4L

  # A linear control cannot supply the next base after its last base.
  # A plasmid can cross the origin. Convert its oriented base back to
  # the original zero-based forward coordinate after identifying CG.
  use <- errors<=4L & cycle<h$length & base==C & compatible &
           (ref$circular[h$first] | position<n-1L)
  which_base <- which(use,arr.ind=TRUE)
  row <- which_base[,1]
  strand <- h$first[row]
  p <- position[which_base]
  reverse <- ref$reverse[strand]
  calls <- data.frame(spot=h$spot[row],name=ref$name[strand],reverse,
    start=h$start[row],length=h$length[row],errors=errors[row],
    mate=1L+(which_base[,2]>151L),cycle=cycle[which_base],offset=offset[which_base],
    pos0=ifelse(reverse==1L,n[row]-1L-p,p),cg=as.integer(following[which_base]==utf8ToInt("G")),
    retained=as.integer(observed[which_base]==C),phred=quality[which_base])
  calls <- calls[order(calls$spot,calls$mate,calls$cycle), ]
  rownames(calls) <- NULL
  list(fragments=fragments,calls=calls)
}
