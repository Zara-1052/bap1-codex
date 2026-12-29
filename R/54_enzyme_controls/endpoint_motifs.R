# 54_enzyme_controls/endpoint_motifs.R
# Input is one chromosome of Bismark observations. In these files
# + indicates protection, not the genomic strand. Use reference G
# for a reverse observation and shift one base back to the CG anchor.
classify_calls <- function(calls,chromosome,ref,bed) {
  pos <- calls$base-1L
  stopifnot(min(pos)>=0,max(pos)<length(ref))
  reverse <- ref[pos+1L]==charToRaw("G")
  anchor <- pos-reverse
  interior <- anchor>=2L & anchor+3L<length(ref)
  safe <- pmax(2L,pmin(anchor,length(ref)-4L))
  cg <- interior & ref[safe+1L]==charToRaw("C") & ref[safe+2L]==charToRaw("G")
  valid <- cg
  bases <- rep(4L,256)
  bases[utf8ToInt("ACGT")+1L] <- 0:3
  id <- integer(length(pos))
  for (offset in c(-2L,-1L,2L,3L)) {
    code <- bases[as.integer(ref[safe+offset+1L])+1L]
    valid <- valid & code<4L
    id <- id*4L+code
  }
  id <- id+1L
  id[!valid] <- NA_integer_
  id[reverse] <- rc[id[reverse]]
  protected <- calls$call=="Z"
  qc <- data.frame(chrom=chromosome,rows=length(pos),boundary=sum(!interior),
     non_cg=sum(interior & !cg),bad_flank=sum(cg & !valid),valid=sum(valid),
     reverse_valid=sum(reverse & valid),non_cg_reverse=sum(interior & !cg & reverse),
     non_cg_protected=sum(interior & !cg & protected))

  # Compare the exact reported base, its expanded interval and
  # both dyad positions. Islands can overlap and are unsorted.
  in_island <- function(first,last) {
    if (is.null(bed)) return(rep(FALSE,length(first)))
    findInterval(last,bed$start)>findInterval(first,bed$end)
  }
  masks <- list(all=valid,base_nonCGI=valid & !in_island(pos,pos),
       expanded_nonCGI=valid & !in_island(pos,pos+1L),
       dyad_nonCGI=valid & !in_island(anchor,anchor+1L))
  counts <- array(0L,c(256L,2L,4L,2L))
  for (s in seq_along(masks)) for (orientation in 0:1) {
    keep <- masks[[s]] & reverse==orientation
    counts[,orientation+1L,s,1L] <- tabulate(id[keep],256L)
    counts[,orientation+1L,s,2L] <- tabulate(id[keep & protected],256L)
  }
  # A second overlap can exclude additional calls just beyond
  # an island. Here p is the one-based number used as zero-width BED.
  boundary <- NULL
  if (!is.null(bed)) {
    p <- calls$base
    blocked <- findInterval(p,bed$start)>findInterval(p,bed$end,left.open=TRUE)
    j <- which(!blocked & p %in% c(bed$start-1L,bed$end+1L))
    j <- j[(p[j]-1L) %in% p[blocked] | (p[j]+1L) %in% p[blocked]]
    if (length(j)) {
      k <- p[j]
      seq <- vapply(k,function(v) rawToChar(ref[(v-3L):(v+3L)]),"")
      word <- ifelse(substr(seq,4,4)=="C",substr(seq,2,7),reverse_word(substr(seq,1,6)))
      take <- substr(word,3,4)=="CG"
      if (any(take)) boundary <- data.frame(chrom=chromosome,p=k[take],hexamer=word[take],class_Z=calls$call[j[take]])
    }
  }
  list(counts=counts,qc=qc,boundary=boundary)
}
