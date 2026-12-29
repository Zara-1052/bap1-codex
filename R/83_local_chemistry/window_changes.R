# 83_local_chemistry/window_changes.R
# Hold the adult assay identity fixed when moving out from an anchor.
# A window assignment evaluates the adult batch opposite the selected
# batch, within the indicated sex. CAC has no individual pool column.
source("81_joint_sites/selected_panel.R")
change_fields <- c("T","M","H","CAC","T5","pooled")
spatial_change <- function(x,control,field) {
  if (field=="CAC") return(x$CAC_mut-x$CAC_ctrl)
  level <- function(j) {
    if (field=="pooled") return(100*x[[paste0("mod",j)]]/x[[paste0("cov",j)]])
    if (field=="T5") return(x[[paste0("T5_",j)]])
    x[[paste0(field,j)]]
  }
  level(control+4L)-level(control)
}
# A zero difference enters neither sign call. Strong loss at the
# center must exceed five points and the outer gain must exceed one.
change_patterns <- function(core,mid,outer) {
  data.frame(lower_core=core<0,positive_outer=outer>0,lower_core_higher_outer=core<0 & outer>0,
    reverse=core>0 & outer<0,lower_core_higher_mid=core<0 & mid>0,reverse_mid=core>0 & mid<0,
    strong=core< -5 & outer>1,strong_opposite=core>5 & outer< -1,
    same_positive=core>0 & outer>0,same_negative=core<0 & outer<0,
    lower_than_outer=core<outer,higher_than_outer=core>outer,
    lower_by5=core-outer< -5,higher_by5=core-outer>5)
}
pattern_counts <- function(d,weights,mask) {
  x <- d[mask, ]
  w <- weights[mask]
  q <- w/sum(w)
  flags <- change_patterns(x$core,x$mid,x$outer)
  stopifnot(!anyNA(flags))
  counts <- colSums(flags)
  fractions <- 100*colSums(as.matrix(flags)*q)
  names(fractions) <- paste0(names(fractions),"_pct")
  data.frame(n=nrow(x),retained=sum(w),ess=1/sum(q^2),core=sum(q*x$core),mid=sum(q*x$mid),
     outer=sum(q*x$outer),median_gap=median(x$core-x$outer),as.list(counts),as.list(fractions))
}
