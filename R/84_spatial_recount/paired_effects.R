# 84_spatial_recount/paired_effects.R
# Match the U effect separately with and without a large Ac loss.
source("84_spatial_recount/refitted_effects.R")
# Add four H3K27ac changes measured in a calibration-only collection.
# The next step includes these same changes plus two assays measured
# in the adult cohort. Those two changes are not withheld outcomes.
activity_adjustment <- function(x,signal,r,step) {
  if (step=="control") return(x)
  for (z in c(central_bands,"full")) {
    key <- paste(z,"ac",r$cal_ac,sep="_")
    x[[paste0("AcChange_",z)]] <- mark_delta(signal,key)
  }
  if (step=="cal_Ac") return(x)
  stopifnot(step=="cal_Ac_ATAC_K36")
  for (mark in c("atac","k36me2")) for (z in central_bands) {
    key <- paste(z,"adult",mark,sep="_")
    x[[paste0(mark,"change_",z)]] <- mark_delta(signal,key)
  }
  x
}
# Hold the fitted weights fixed when omitting an autosome. The
# corresponding female and male DNA pool depend on the held fold.
held_profile <- function(dna,chrom,fold,w) {
  W <- deletion_weights(chrom[w$row+1L],w$w)
  ctrl <- c(9L,11L)-fold
  lapply(dna,function(d) {
    v <- d[w$row+1L, ]
    cg <- as.matrix(v[paste0("T",ctrl+4L)])-as.matrix(v[paste0("T",ctrl)])
    colnames(cg) <- c("F","M")
    W %*% cbind(cg,CAC=v$CAC_mut-v$CAC_ctrl)
  })
}

# For one positive and one comparison arm, return the balanced
# difference, support, held profiles and remaining covariate gaps.
evaluate_pair <- function(fit,x,dna,chrom,y,fold,arms) {
  by_group <- lapply(arms,function(arm) {
    ix <- which(fit$weights$group==arm)
    w <- fit$weights[ix, ]
    list(mean=drop(crossprod(w$w,as.matrix(x[ix, ]))),
         outcome=arm_outcome(w$row,w$w,y),profile=held_profile(dna,chrom,fold,w))
  })
  a <- by_group[[1]]
  b <- by_group[[2]]
  gap <- abs(a$mean-b$mean)/ifelse(fit$spread>1e-7,fit$spread,1)
  best <- min(a$outcome["ess"],b$outcome["ess"])
  largest <- max(a$outcome["largest"],b$outcome["largest"])
  difference <- (a$outcome-b$outcome)[-c(1:3)]
  estimates <- data.frame(min_ess=best,largest,max_gap=max(gap),as.list(difference))
  change <- Map("-",a$profile,b$profile)
  profiles <- dplyr::bind_rows(lapply(names(change),function(z)
      data.frame(zone=z,omit=0:19,change[[z]])))
  list(estimates=estimates,profiles=profiles,balance=data.frame(term=names(x),
       positive=a$mean,comparison=b$mean,standardized=gap,row.names=NULL))
}
