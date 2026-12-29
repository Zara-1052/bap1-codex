# 29_raw/public_pairs.R
# Use the htslib field decoder from 20b. Selection, the outer
# interval and the quality and orientation fields are defined in R.
source("20_fragments/mate_table.R")
adult_pairs <- function(z,chromosome,lengths,whole=FALSE) {
  even <- seq.int(2L,nrow(z),2L)
  odd <- even-1L
  # If the two mates were emitted in reverse order, exchange them
  # before checking the read flags and recorded mate positions.
  flag <- z[,"flag"]
  r1 <- odd+as.integer(bitwAnd(flag[odd],128L)!=0L)
  r2 <- even-(r1-odd)
  if (any(z[even,"same_name"]!=1L | bitwAnd(flag[r1],64L)==0L | bitwAnd(flag[r2],128L)==0L |
          bitwAnd(bitwOr(flag[r1],flag[r2]),2304L)!=0L)) stop("Unexpected mate, secondary or supplementary alignment")
  proper <- bitwAnd(flag[r1],2L)!=0L & bitwAnd(flag[r2],2L)!=0L
  a <- z[r1[proper],,drop=FALSE]
  b <- z[r2[proper],,drop=FALSE]
  stopifnot(all(a[,"tid"]==b[,"tid"] & a[,"tid"]>=0L & a[,"pos"]==b[,"mpos"]))
  # The compiled reader used after the first library also checked
  # the reciprocal mapped position. Neither branch filters on TLEN.
  if (!whole) stopifnot(all(a[,"mtid"]==b[,"tid"] & a[,"mpos"]==b[,"pos"]))
  ch <- chromosome[a[,"tid"]+1L]
  use <- ch %in% 1:19
  a <- a[use,,drop=FALSE]
  b <- b[use,,drop=FALSE]
  left <- pmin(a[,"pos"],b[,"pos"])
  right <- pmax(a[,"end"],b[,"end"])
  span <- right-left
  stopifnot(all(left>=0 & span>0 & span<65536L & right<=lengths[ch[use]]))
  regions <- data.table(ch=ch[use],left=left,span=span,mapq=pmin(a[,"q"],b[,"q"]),
                       fwd_r1=as.integer(bitwAnd(a[,"flag"],16L)==0L))
  disagree <- if (whole) NA_real_ else sum(abs(a[,"tlen"])!=span | abs(b[,"tlen"])!=span)
  totals <- c(all_pairs=length(r1),proper=sum(proper),autosomes=nrow(regions),sex_x=sum(ch==20L,na.rm=TRUE),
       sex_y=sum(ch==21L,na.rm=TRUE),mapq30=sum(regions$mapq>=30L),disagree_tlen=disagree)
  list(fragments=regions,totals=totals)
}
# Preserve the original integer widths and sorted column order.
write_adult_pairs <- function(x,file) {
  pa <- reticulate::import("pyarrow",convert=FALSE)
  pq <- reticulate::import("pyarrow.parquet",convert=FALSE)
  types <- list(pa$uint8(),pa$uint32(),pa$uint16(),pa$uint8(),pa$uint8())
  arrays <- Map(function(v,type) pa$array(v,type=type),x,types)
  table <- pa$Table$from_arrays(unname(arrays),names=as.list(names(x)))
  pq$write_table(table,file,compression="zstd",use_dictionary=as.list(setdiff(names(x),"left")))
  invisible(file)
}
