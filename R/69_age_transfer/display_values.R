# 69_age_transfer/display_values.R
# Reconstruct reported point estimates, bounds and ranges from the
# complete tables. Keep named unrounded numbers in the order discussed.
statement <- function(document,line,values) {
  stopifnot(!is.null(names(values)),all(nzchar(names(values))),all(is.finite(values)))
  data.frame(document,line,item=seq_along(values),metric=names(values),value=unname(values))
}
range_pair <- function(name,x) {
  setNames(range(x),paste(name,c("minimum","maximum")))
}
interval <- function(name,x) {
  stopifnot(nrow(x)==1L)
  center <- if ("estimate" %in% names(x)) x$estimate else x$value
  setNames(c(center,x$lo,x$hi),paste(name,c("estimate","lower","upper")))
}
age_rows <- function(stage,group,method="aligned",assay="T",coverage="paired1",
                     term=if (method=="aligned") "gap" else "A",mode="main") {
  rows <- stage$estimates
  z <- rows[rows$group==group & rows$method==method & rows$endpoint==term &
            rows$assay==assay & rows$coverage==coverage & rows$mode==mode,]
  stopifnot(nrow(z)==3L,identical(z$stage,c("P7","P21","change")))
  z
}
stage_support <- function(stage,group,method="aligned",coverage="paired1") {
  n <- stage$support
  data <- n[n$group==group & n$method==method & n$coverage==coverage & n$assay=="T",]
  stopifnot(identical(data$split,c(11L,12L,21L,22L)))
  data$n
}
gap_row <- function(stage,group) {
  x <- age_rows(stage,group)
  counts <- if (group=="gain_minus_loss") numeric() else range_pair("paired sites",stage_support(stage,group))
  c(counts,P7=x$value[1],P21=x$value[2],interval("change",x[3,]))
}
slope_row <- function(stage,prefix=FALSE) {
  gain <- age_rows(stage,"gain","score")
  loss <- age_rows(stage,"loss","score")
  gap <- age_rows(stage,"gain_minus_loss","score")
  n <- range_pair("loss sites",stage_support(stage,"loss","score"))
  b <- interval("loss slope",loss[3,])
  c(range_pair("gain sites",stage_support(stage,"gain","score")),
    P7=gain$value[1],P21=gain$value[2],interval("gain slope",gain[3,]),
    if (prefix) c(b,n) else c(n,b),interval("gain minus loss slope",gap[3,]))
}
technical_range <- function(stage,modes,group,method,assay="T",coverage="paired1") {
  vapply(modes,function(mode) age_rows(stage,group,method,assay,coverage,mode=mode)$value[3],0)
}
merged_values <- function(stage,group,assay="T",endpoint="total") {
  age_rows(stage,group,"merged",assay,"any",term=endpoint)$value
}
neighbor_tm <- function(stage,endpoint,rule="dyad1",group="gain_minus_loss") {
  x <- stage$neighbors
  y <- x[x$rule==rule & x$group==group & x$method=="common" &
         x$term=="TM" & x$endpoint==endpoint,]
  stopifnot(nrow(y)==1L)
  y
}
chemical_row <- function(data,effect) {
  x <- data[data$effect==effect,]
  stopifnot(nrow(x)==5L)
  c(setNames(x$estimate[match(c("T","M","H"),x$field)],c("T","M","H")),
    interval("M minus H",x[x$field=="M_minus_H",]))
}
