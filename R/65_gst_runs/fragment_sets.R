# 65_gst_runs/fragment_sets.R
# R interval operations on one chromosome of measured GST fragments.
# Coordinates are zero-based and half-open on both sides. A fragment
# touching two test regions contributes one observation to each.
overlap_totals <- function(s,e,a,b) {
  findInterval(b,sort.int(s,method="radix"),left.open=TRUE)-
    findInterval(a,sort.int(e,method="radix"))
}
midpoint_totals <- function(mid,a,b) {
  m <- sort.int(mid,method="radix")
  findInterval(b,m,left.open=TRUE)-findInterval(a,m,left.open=TRUE)
}
# In contrast to adding counts over regions, measure unique fragments
# that hit at least one region. A physical fragment counts at most once.
in_union <- function(s,e,a,b) {
  if (!length(a)) return(rep(FALSE,length(s)))
  j <- order(a,b,method="radix")
  rank <- findInterval(e,a[j],left.open=TRUE)
  rank>0L & c(-Inf,cummax(b[j]))[rank+1L]>s
}
gst_region <- function(set) {
  if (set=="feb") return(read_gst("feb_windows.rds"))
  if (set=="genes") return(read_gst("gene_windows.rds"))
  read_gst(paste0("regions_",set,".rds"),young_tables)
}
gst_counts <- function(set,rule) read_gst(file.path("fragments",paste0(set,"_",rule,".rds")))
