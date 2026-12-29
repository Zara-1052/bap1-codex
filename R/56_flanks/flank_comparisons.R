# 56_flanks/flank_comparisons.R
# Work within one screen at a time. Young/old and WT/cKO occupy the
# first and second pairs of sample columns, respectively. In the pilot
# each split selects a single measured pair. Nanopore has two controls.
source("56_flanks/flank_inputs.R")
flank_contrasts <- function(fit,stage,screen) {
  labels <- names(flank_mice(stage,screen))
  stopifnot(setequal(names(fit),labels))
  fit <- fit[labels]
  if (startsWith(stage,"nano")) return(list(average=(fit[[1]]+fit[[2]])/2))
  if (stage=="pilot") return(list(control=fit[[1]],perturbed=fit[[2]],difference=fit[[2]]-fit[[1]]))
  control <- (fit[[1]]+fit[[2]])/2
  perturbed <- (fit[[3]]+fit[[4]])/2
  pair1 <- fit[[3]]-fit[[1]]
  pair2 <- fit[[4]]-fit[[2]]
  list(control=control,perturbed=perturbed,difference=(pair1+pair2)/2,pair1=pair1,pair2=pair2)
}
# Average in each omission before quantifying the uncertainty. Range
# across screens describes the full-data sensitivity to site selection.
flank_interval <- function(values) {
  mean <- Reduce("+",values)/length(values)
  design <- expand.grid(term=flank_fields,method=flank_methods,stringsAsFactors=FALSE)
  flatten <- function(x) {
    data <- matrix(aperm(x,c(1,3,2)),nrow=20L)
    colnames(data) <- paste(design$method,design$term)
    data
  }
  estimates <- flatten(mean)
  complete <- do.call(rbind,lapply(values,function(x) flatten(x)[1,]))
  interval <- genomic_interval(estimates)
  results <- data.frame(design,interval[,-1],split_low=apply(complete,2,min),
                      split_high=apply(complete,2,max),row.names=NULL)
  list(summary=results,deletions=t(estimates))
}
