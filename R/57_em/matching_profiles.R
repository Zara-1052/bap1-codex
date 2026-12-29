# 57_em/matching_profiles.R
# Age labels come from the selection pools. To avoid fitting to errors
# in the measured responses we also take every calibration variable from
# other pools or unrelated animals.
source("57_em/linked_profiles.R")
source("shared/stratified_overlap.R")
level_terms <- c("control","control_H","em_mean")
orientation_terms <- c(level_terms,"em_gap","E_gap_x_A","E_gap_x_TM","C_x_A","C_x_TM","C_x_gap")
response_terms <- c(orientation_terms,"difference","em_change","C_x_change","A_x_change","TM_x_change")
outside_terms <- c("He_mean","He_gap","nano_mean","nano_gap","nano_H","He_gap_x_A","nano_gap_x_A")
square_terms <- c("control","control_H","em_mean","em_gap","difference","em_change")

# The younger pair of the He study and two nanopore mice are independent
# observations of normal levels. Require support in each technical library.
normal_matching <- function(registry,x) {
  assays <- external_levels(registry)
  good <- registry$same_mm9 & assays$minimum$nano>=5 &
          apply(registry$WGBS[,1:2,,2],1,min)>=3
  y <- assays$level
  he <- (y$He[,1,]+y$He[,2,])/2
  nano <- (y$nano[,1,]+y$nano[,2,])/2
  H <- rowMeans((y$nano_H[,1,]+y$nano_H[,2,])/2)
  gap <- he[,1]-he[,2]
  dn <- nano[,1]-nano[,2]
  covariates <- data.frame(He_mean=rowMeans(he),He_gap=gap,nano_mean=rowMeans(nano),nano_gap=dn,
           nano_H=H,He_gap_x_A=gap*x[,"A"],nano_gap_x_A=dn*x[,"A"])
  stopifnot(all(is.finite(as.matrix(covariates[good,]))))
  list(valid=good,covariates=covariates)
}
# The matched evoC counts use classified depth (modified plus
# unmodified). Average sexes after dividing in each library.
other_batch <- function(registry,v,x,measured) {
  selection <- 3L-measured
  offsets <- c(8L,10L,12L,14L)+selection
  calls <- registry$evo[,offsets,]
  stopifnot(identical(dimnames(calls)[[3]],c("num_mc","num_hmc","num_modc","num_c")))
  depth <- calls[,,3]+calls[,,4]
  stopifnot(min(depth)>0)
  rate <- 100*calls[,,3]/depth
  control <- rowMeans(rate[,1:2])
  H <- rowMeans(100*calls[,1:2,2]/depth[,1:2])
  difference <- rowMeans(rate[,3:4])-control
  before <- (v[,selection,]+v[,selection+2L,])/2
  after <- (v[,selection+4L,]+v[,selection+6L,])/2
  mean <- rowMeans(before)
  gap <- before[,1]-before[,2]
  change <- rowMeans(after)-mean
  a <- x[,"A"]
  tm <- x[,"TM"]
  data.frame(control,control_H=H,difference,em_mean=mean,em_gap=gap,em_change=change,
        E_gap_x_A=gap*a,E_gap_x_TM=gap*tm,C_x_A=control*a,C_x_TM=control*tm,C_x_gap=control*gap,
        C_x_change=control*change,A_x_change=a*change,TM_x_change=tm*change)
}
# Center on all eligible sites before restricting to strata with both
# groups. A model without covariates can still balance exact 8-mers.
matching_matrix <- function(data,terms) {
  main <- as.matrix(data[terms])
  squared <- intersect(square_terms,terms)
  if (length(squared)) {
    x <- as.matrix(data[squared])
    quadratic <- sweep(x,2,colMeans(x))^2
    colnames(quadratic) <- paste0(squared,"_squared")
    main <- cbind(main,quadratic)
  }
  main
}
weight_options <- function(case) {
  common <- list(unweighted=character(),motif=character(),level=level_terms,
                 orientation=orientation_terms,level_change=response_terms)
  if (case=="gain") c(common,list(shared_motif=character(),independent=c(level_terms,outside_terms),
                                 joint=c(response_terms,outside_terms)))
  else c(common,list(no_motif=response_terms))
}
