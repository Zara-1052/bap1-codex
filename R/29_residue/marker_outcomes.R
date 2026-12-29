# 29_residue/marker_outcomes.R
# After nomination distinguish pooled counts from average log
# levels. Compare the two arms on the same set of libraries.
source("29_residue/three_mark_inputs.R")
readout_panel <- function(id) {
  panel <- readRDS(file.path(measured_root,"methyl_readouts.rds"))
  stopifnot(identical(panel$landmark,id))
  panel$profiles
}
marker_responses <- function(panel,weights,chrom,draws,held=NULL) {
  measured <- list()
  for (label in names(panel)) {
    channel <- panel[[label]]
    if (channel$mode=="unique") next
    y <- channel$values
    meta <- channel$meta
    if (!is.null(held) && channel$outcome=="adult") {
      y <- y[,held,drop=FALSE]
      meta <- meta[held]
    }
    type <- if (channel$scale=="ratio") "ratio" else "difference"
    contrast <- population_contrast(y,weights[,1],weights[,2],chrom,draws,type)
    arm <- crossprod(weights,y)
    if (type=="ratio") arm <- log2(arm)
    stopifnot(max(abs(arm[1,]-arm[2,]-contrast$value))<1e-9)
    measured[[label]] <- list(value=contrast$value,boot=contrast$boot,arm=arm,meta=meta,
                       outcome=channel$outcome,scale=channel$scale)
  }
  measured
}
marker_estimates <- function(measured,stamp) {
  estimates <- libraries <- fits <- list()
  for (name in names(measured)) {
    item <- measured[[name]]
    fit <- reference_fit(item$value,item$meta,item$boot)
    key <- cbind(stamp,outcome=item$outcome,scale=item$scale)
    estimates[[name]] <- cbind(key,fit$row)
    libraries[[name]] <- cbind(key,item$meta[,.(sample=key,condition,collection,sex)],
                higher=item$arm[1,],lower=item$arm[2,],contrast=item$value)
    if (item$outcome %in% c("early","adult"))
      fits[[item$scale]][[item$outcome]] <- fit
  }
  for (scale in names(fits)) {
    age <- reference_age(fits[[scale]]$early,fits[[scale]]$adult)
    estimates[[scale]] <- cbind(stamp,outcome="adult_minus_early",scale=scale,age)
  }
  list(effects=rbindlist(estimates,use.names=TRUE),samples=rbindlist(libraries))
}
