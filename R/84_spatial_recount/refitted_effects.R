# 84_spatial_recount/refitted_effects.R
# Use the dates reserved for testing and the two held-out DNA pairs.
# Return all outcomes in the same row order as the control design.
source("84_spatial_recount/neutral_design.R")
source("84_spatial_recount/newton_balance.R")
mark_delta <- function(signal,key) signal[[paste0(key,"_mut")]]-signal[[paste0(key,"_ctrl")]]
evaluation_fields <- function(dna,signal,r,fold) {
  values <- list()
  for (z in central_bands) {
    v <- dna[[z]]
    for (k in c("CAC","CC")) values[[paste(z,k,sep="_")]] <- mark_delta(v,k)
    for (age in c("adult","P12")) {
      offset <- if (age=="adult") 8L else 0L
      controls <- offset+c(1L,3L)-fold
      before <- as.matrix(v[paste0("T",controls)])
      after <- as.matrix(v[paste0("T",controls+4L)])
      values[[paste(z,age,sep="_")]] <- rowMeans(after-before)
      values[[paste(z,age,"base",sep="_")]] <- rowMeans(before)
    }
    for (mark in c("ub","ac")) {
      day <- r[[paste0("test_",mark)]]
      values[[paste(z,mark,sep="_")]] <- mark_delta(signal,paste(z,mark,day,sep="_"))
    }
    for (mark in c("k4","k36me2","k27","atac"))
      values[[paste(z,mark,sep="_")]] <- mark_delta(signal,paste(z,"adult",mark,sep="_"))
  }
  do.call(cbind,values)
}
# A positive weight is mass within one group, not a sample count.
# ESS is the equivalent number of equally weighted elements.
arm_outcome <- function(id,w,effects) {
  stopifnot(abs(sum(w)-1)<1e-8)
  y <- effects[id+1L,,drop=FALSE]
  if (!all(is.finite(y))) stop("Nonfinite outcome in row ",id[which(!is.finite(y),arr.ind=TRUE)[1,1]])
  c(n=length(w),ess=1/sum(w^2),largest=max(w),drop(crossprod(w,y)))
}
fit_directory <- file.path(audit_root,"fits")
# Preserve the site order from the nomination. The model ID is a
# zero-based index into the corresponding inputs table.
fit_record <- function(design,frame,arms,id) {
  fit <- newton_balance(design,frame$group,arms)
  inputs <- input_identity(design,arms,id)
  inputs$gradient <- fit$error
  inputs$updates <- nrow(fit$path)-1L
  inputs$halvings <- sum(-log2(fit$path$fraction),na.rm=TRUE)
  weights <- data.frame(fit=id,frame,w=fit$w,row.names=NULL)
  list(inputs=inputs,weights=weights,spread=fit$spread)
}
