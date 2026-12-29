# 45_acquisition/history_estimates.R
# Calculate DNA outcomes from the test pools, then assess fixed-weight
# chromosome sensitivity without reselecting any locus.
source("45_acquisition/history_variables.R")
source("45_acquisition/trajectories.R")
source("45_acquisition/genomic_intervals.R")
source("shared/stratified_overlap.R")

held_sex_measurements <- function(x,early,late,sex,pools) {
  index <- age_roles(early,late,pools)$test[,match(sex,c("F","M"))]
  y <- list()
  for (mark in c("mc","hmc","total")) {
    v <- x[paste0(mark,index-1L)]
    e <- v[[2]]-v[[1]]
    a <- v[[4]]-v[[3]]
    values <- list(P12_ctrl=v[[1]],P12_mut=v[[2]],adult_ctrl=v[[3]],adult_mut=v[[4]],
      P12=e,adult=a,normal=v[[3]]-v[[1]],mut_age=v[[4]]-v[[2]],interaction=a-e)
    y[paste(mark,names(values),sep="_")] <- values
  }
  as.data.frame(y)
}
weighted_omissions <- function(y,w,chrom) {
  stopifnot(length(chrom)==nrow(y),ncol(w)==length(chrom),all(is.finite(y)))
  id <- match(chrom,autosomes)
  stopifnot(!anyNA(id))
  measure <- function(weight) {
    full <- crossprod(weight,y)
    selected <- rowsum(cbind(weight,weight*y),id)
    omitted <- matrix(0,19L,ncol(y)+1L)
    omitted[as.integer(rownames(selected)), ] <- selected
    mass <- omitted[,1]
    stopifnot(max(mass)<1)
    remaining <- -sweep(omitted[,-1,drop=FALSE],2,as.vector(full),"-")/(1-mass)
    result <- rbind(full,remaining)
    rownames(result) <- c("full",autosomes)
    result
  }
  a <- measure(w[1, ])
  b <- measure(w[2, ])
  list(gain=a,loss=b,difference=b-a)
}
