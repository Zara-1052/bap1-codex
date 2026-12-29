# 63_chromatin_identity/mate_quality.R
# Check reciprocal primary alignments for every eligible read-one template.
both_mates <- function(row,chr,locus_windows) {
  regions <- locus_windows[locus_windows$chrom==chr,]
  fields <- c("qname","pos","mpos","mrnm","flag","mapq","isize")
  x <- scan_interval(row$path,chr,min(regions$start)-2000L,max(regions$end)+2000L,fields)
  span <- abs(x$isize)
  start <- pmin(x$pos,x$mpos)-1L
  midpoint <- start+span%/%2L
  in_scope <- Reduce("|",lapply(seq_len(nrow(regions)),function(k)
    midpoint>=regions$start[k] & midpoint<regions$end[k]))
  read_one <- which(usable_read(x) & bitwAnd(x$flag,66L)==66L & x$mrnm==chr &
                      span>=1L & span<=2000L & in_scope)
  read_two <- which(bitwAnd(x$flag,128L)!=0L & bitwAnd(x$flag,2308L)==0L & x$mrnm==chr)
  # Join on the full query name and reciprocal mate positions. The matching
  # key is independent of the MAPQ we are about to inspect.
  key1 <- paste(x$qname[read_one],x$pos[read_one],x$mpos[read_one])
  key2 <- paste(x$qname[read_two],x$mpos[read_two],x$pos[read_two])
  matched <- match(key1,key2)
  ambiguous <- duplicated(key2) | duplicated(key2,fromLast=TRUE)
  bad <- which(is.na(matched) | ambiguous[matched])
  if (length(bad)) stop(row$library," ",chr," ambiguous or absent reciprocal mate ",key1[bad[1]])
  mate <- read_two[matched]
  stopifnot(all(span[mate]==span[read_one]))
  do.call(rbind,lapply(seq_len(nrow(regions)),function(k) {
    region <- regions[k,]
    use <- midpoint[read_one]>=region$start & midpoint[read_one]<region$end
    a <- read_one[use]
    b <- mate[use]
    accepted <- x$mapq[b]>=30L
    unique_templates <- function(i) nrow(unique(data.frame(start=start[i],width=span[i])))
    data.frame(library=row$library,region=region$region,chrom=chr,start=region$start,
      old_raw=length(a),raw=sum(accepted),excluded=sum(!accepted),
      old_collapsed=unique_templates(a),collapsed=unique_templates(a[accepted]))
  }))
}
