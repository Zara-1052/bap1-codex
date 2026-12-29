# 29_takei/conditional_profiles.R
# Compare normal H3K27me2 measurements within H3K27me3 strata.
source("29_takei/site_responses.R")
spatial_choices <- c(intensity="H3K27me2",frequency="above__H3K27me2",
   without_K27me3="tri_di_only",both_marks="tri_both",cell_weighted="cell_tri_di_only")
spatial_controls <- c("H3K27me3","H3K27ac","H3K9me3","above__H3K27me3",
                      "H4K20me3","SF3A66","RNAPIISer5-P")
conditional_rules <- c("unweighted","conditional","baseline_A","baseline_B")
population_names <- c(assigned="stratified",all="allspots")
conditional_keys <- c("selection","assign_rep","checked_rep","rule")

# The deposited medians use the full regional spot set. Reproduce
# threshold fractions either among allele-clustered spots or, for the
# sensitivity, among all eligible spots. Match by full region ID.
normal_profiles <- function(d,population) {
  used <- c(unname(spatial_choices),spatial_controls)
  update <- c("above__H3K27me2","above__H3K27me3","tri_di_only","tri_both","cell_tri_di_only")
  lapply(1:2,function(r) {
    first <- as.data.table(readRDS(file.path(takei_root,paste0("replicate_",r,".rds"))))
    x <- first[cell_type=="Granule"][match(d$bin_id,bin_id)]
    stopifnot(identical(x$bin_id,d$bin_id),min(x$spots)>=30L,min(x$cells)>=10L)
    data <- x[,..used]
    if (population=="assigned") {
      second <- readRDS(file.path(takei_root,paste0("assigned_",r,".rds")))
      f <- second[cell_type=="Granule"][match(d$bin_id,bin_id)]
      stopifnot(identical(f$bin_id,d$bin_id),min(f$spots)>=30L,min(f$cells)>=10L,all(f$spots<=x$spots))
      data[,(update):=f[,update,with=FALSE]]
    }
    stopifnot(all(is.finite(as.matrix(data))))
    data
  })
}

# Put values on a decile boundary in the lower group. Within that
# group, include every tied observation at the two quartile cutoffs.
stratified_quarters <- function(profile,marker) {
  field <- if (marker=="H3K27me2") "H3K27me3" else "above__H3K27me3"
  control <- profile[[field]]
  boundaries <- quantile(control,seq(0,1,.1),type=7,names=FALSE)
  stopifnot(length(unique(boundaries))==11L)
  stratum <- findInterval(control,boundaries[2:10],left.open=TRUE)
  scores <- data.table(stratum=stratum,value=profile[[marker]],control=control)
  scores[,low:=quantile(value,.25,type=7,names=FALSE),by=stratum]
  scores[,high:=quantile(value,.75,type=7,names=FALSE),by=stratum]
  stopifnot(all(scores$low<scores$high))
  scores[,keep:=value<=low | value>=high]
  scores[,upper:=value>=high]
  scores[,boundary_low:=boundaries[stratum+1L]]
  scores[,boundary_high:=boundaries[stratum+2L]]
  scores
}

# The conditional match adds the median and threshold fraction of
# H3K27me3 in the assigning image and nine stratum indicators. The
# baseline variants add two control-only chromatin summaries. Their
# complementary adult pair sets supply the test measurements.
conditional_design <- function(d,profile,group,field,rule) {
  if (rule=="unweighted") return(matrix(numeric(),nrow=nrow(d),ncol=0L))
  x <- site_design(d,"Granule_H3K27me2","local")
  for (tag in c("H3K27me3","above__H3K27me3")) {
    v <- profile[[tag]]
    square <- v^2
    if (tag=="H3K27me3") square <- float32(square)
    x <- cbind(x,v,square)
    colnames(x)[ncol(x)-1:0] <- c(tag,paste0(tag,"_sq"))
  }
  labels <- sort(unique(group))[-1L]
  dummy <- 1*outer(group,labels,"==")
  colnames(dummy) <- paste0("stratum_",labels)
  x <- cbind(x,dummy)
  if (rule %in% c("baseline_A","baseline_B")) {
    control <- if (rule=="baseline_A") d$me3_a_c else d$me3_b_c
    level <- if (rule=="baseline_A") d$control_A else d$control_B
    x <- cbind(x,control=control,control_sq=float32(control^2),control_level=level)
  }
  if (field %in% colnames(x)) stop("Cannot match the ranking variable to itself")
  x
}

# Return selected and independently checked image gaps within the
# same enrolled sites, with a small set of local response diagnostics.
assess_conditional <- function(d,original,test,field,fit,high,n_total) {
  h <- fit$high
  l <- fit$low
  shift <- function(v) sum((h-l)*v)
  data.table(n_total=n_total,n=nrow(d),n_high=sum(high),n_low=sum(!high),
      ess_high=1/sum(h^2),ess_low=1/sum(l^2),max_smd=max(c(0,abs(fit$balance$weighted_smd))),
      selected=shift(original[[field]]),checked=shift(test[[field]]),
      checked_high=sum(h*test[[field]]),checked_low=sum(l*test[[field]]),
      checked_me3=shift(test$H3K27me3),checked_me3_fraction=shift(test$above__H3K27me3),
      checked_ac=shift(test$H3K27ac),checked_me2=shift(test$H3K27me2),
      diff_K36=shift(d$k36me2_d),shift_ac=shift(d$ac_d),shift_ub=shift(d$ub_d))
}
