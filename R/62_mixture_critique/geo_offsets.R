# 62_mixture_critique/geo_offsets.R
# Read positions relative to a plus-strand C. Negative offsets refer
# to upstream bases. Undefined BigWig measurements remain missing.
track_labels <- c("P7_h","P7_m","P21_h","P21_m")
shifts <- -2L:3L
at_positions <- function(chr,size,positions,tracks) {
  result <- array(NA_real_,c(length(positions),length(tracks),length(shifts)),
                  dimnames=list(NULL,track_labels,as.character(shifts)))
  reader <- reticulate::import("pyBigWig",convert=FALSE)
  for (track in seq_along(tracks)) {
    db <- reader$open(tracks[track])
    stopifnot(reticulate::py_to_r(db$chroms(chr))==size)
    for (lo in seq.int(0L,size-1L,by=8000000L)) {
      hi <- min(lo+8000000L,size)
      i <- which(positions>=lo & positions<hi)
      if (!length(i)) next
      start <- max(0L,lo-2L)
      end <- min(size,hi+3L)
      values <- array_from_file(db$values(chr,as.integer(start),as.integer(end),numpy=TRUE))
      # A zero-based genomic coordinate maps to a one-based index
      # within the current buffer. Keep flanking positions across chunks.
      offsets <- outer(positions[i]-start+1L,shifts,"+")
      stopifnot(min(offsets)>=1L,max(offsets)<=length(values))
      result[i,track,] <- matrix(values[offsets],nrow=length(i))
    }
    db$close()
  }
  result
}
offset_summary <- function(v,group,chr) {
  tag <- data.frame(group=group,chrom=chr,n=dim(v)[1])
  offsets <- pairs <- overlap <- list()
  for (track in track_labels) for (delta in shifts) {
    x <- v[,track,as.character(delta)]
    offsets[[length(offsets)+1L]] <- data.frame(tag,track=track,offset=delta,
      covered=sum(is.finite(x)),positive=sum(x>0,na.rm=TRUE),zero=sum(x==0,na.rm=TRUE),
      total=sum(x,na.rm=TRUE))
  }
  for (age in c("P7","P21")) {
    h <- v[,paste0(age,"_h"),]
    m <- v[,paste0(age,"_m"),]
    # Compare each candidate alignment of the two marks. The pair
    # totals count positions, including explicit published zeroes.
    for (a in 0:2) for (b in 0:2) {
      x <- h[,as.character(a)]
      y <- m[,as.character(b)]
      both <- is.finite(x) & is.finite(y)
      total <- x[both]+y[both]
      pairs[[length(pairs)+1L]] <- data.frame(tag,age=age,h_offset=a,m_offset=b,n_h=sum(is.finite(x)),
        n_m=sum(is.finite(y)),n_both=sum(both),h_only=sum(is.finite(x) & !is.finite(y)),
        h_positive_pair=sum(x[both]>0),both_positive=sum(x[both]>0 & y[both]>0),
        excess=sum(total>100.0001),exact100=sum(abs(total-100)<.0001),sum_pair=sum(total))
    }
    for (shift in 0:1) for (side in 0:1) {
      have <- is.finite(h[,as.character(shift+side)])
      same <- is.finite(m[have,as.character(shift+side)])
      other <- is.finite(m[have,as.character(shift+1L-side)])
      classes <- tabulate(1L+as.integer(same)+2L*as.integer(other),nbins=4L)
      stopifnot(sum(classes)==sum(have))
      overlap[[length(overlap)+1L]] <- data.frame(tag,age=age,shift=shift,h_position=side+shift,
        n_h=sum(have),m_neither=classes[1],m_same_only=classes[2],m_opposite_only=classes[3],m_both=classes[4])
    }
  }
  list(offset=do.call(rbind,offsets),pair=do.call(rbind,pairs),overlap=do.call(rbind,overlap))
}
