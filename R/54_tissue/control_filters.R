# 54_tissue/control_filters.R
# Reject repeat fragments within the chosen blocks of one run.
# The first spot wins even if it later fails a quality filter.
mark_control_duplicates <- function(calls) {
  x <- data.table::as.data.table(calls)
  data.table::setorder(x,spot,mate,cycle)
  if (anyDuplicated(x,by=c("spot","mate","cycle"))) stop("Duplicate cycle in control records")
  first <- x[!duplicated(spot)]
  repeated <- first$spot[duplicated(first,by=c("name","reverse","start","length"))]
  x[,duplicate:=spot %in% repeated]
  x[,dyad:=pos0-reverse]
  x
}

# Cycle and offset start at zero. Apply quality, cycle, physical
# fragment margin and duplicate rules before removing mate overlaps.
# In a surviving overlap the first read has priority.
control_rules <- c("main","mate1","mate2","exact","long","strict","all_pairs",
                   "remove_hot","drop_high","drop_end")
keep_control_calls <- function(x,rule="main") {
  stopifnot(rule %in% control_rules)
  margin <- if (rule=="strict") 15L else 10L
  quality <- if (rule=="strict") 30L else 20L
  ok <- x$cycle>=margin & x$cycle<=150L-margin & x$phred>=quality &
        x$offset>=margin & x$offset<x$length-margin
  if (rule!="all_pairs") ok <- ok & !x$duplicate
  if (rule=="mate1") ok <- ok & x$mate==1L
  if (rule=="mate2") ok <- ok & x$mate==2L
  if (rule=="exact") ok <- ok & x$errors==0L
  if (rule=="long") ok <- ok & x$length>=302L & x$length<=650L
  if (rule=="remove_hot") ok <- ok & !(x$name=="plasmid_puc19c" & x$dyad>=216L & x$dyad<=328L)
  if (rule=="drop_end") ok <- ok & !(x$name=="plasmid_puc19c" & x$start+x$length>2686L)
  kept <- unique(x[ok],by=c("spot","offset"))
  if (rule=="drop_high") {
    # Diagnose nonconversion using only non-CG bases on this fragment.
    other <- kept[cg==0,.(sites=.N,frac=mean(retained)),by=spot]
    allowed <- other[sites>=10 & frac<=0.10,spot]
    kept <- kept[spot %in% allowed]
  }
  kept
}
control_counts <- function(x,by_block=FALSE) {
  groups <- c("name","cg",if (by_block) "block")
  out <- x[,.(opportunities=.N,kept=sum(retained),fragments=data.table::uniqueN(spot),
              strand_positions=data.table::uniqueN(pos0)),by=groups]
  out[,fraction:=kept/opportunities]
  as.data.frame(out)
}
control_fragments <- function(x) {
  per_spot <- x[,.(fraction=mean(retained)),by=.(name,cg,spot)]
  as.data.frame(per_spot[,.(n=.N,mean=mean(fraction),median=median(fraction),
                     gt10=sum(fraction>0.1),gt90=sum(fraction>0.9)),by=.(name,cg)])
}
