# 29_residue/location_contrasts.R
# Compare the three positions within the very same libraries.
# Pairwise differences retain the same chromosome draw at both
# positions before the collection-adjusted model is fitted.
source("29_residue/gene_arms.R")
marker_areas <- c(gene_regions,"local_minus_tss","local_minus_interior")
gene_marker_contrasts <- function(d,panel,w,draws,key) {
  library <- effects <- list()
  for (metric in c("ratio","meanlog")) {
    models <- list()
    for (mark in names(panel)) {
      series <- panel[[mark]]
      meta <- series$meta
      profiles <- lapply(series$values,function(y)
          population_contrast(y,w[,1L],w[,2L],d$chrom,draws,metric,.025))
      # A direct, equal-width comparison can have exactly equal
      # integer means even if summing pre-scaled doubles differs
      # by a final bit. Cancel the common depth and width first.
      uniform <- all(vapply(1:2,function(j)length(unique(w[w[,j]>0,j]))==1L,TRUE))
      if (metric=="ratio" && uniform) for (region in c("local","tss")) {
        n <- series$counts[[region]]
        first <- colMeans(n[w[,1L]>0,,drop=FALSE])
        second <- colMeans(n[w[,2L]>0,,drop=FALSE])
        direct <- log2(first/second)
        stopifnot(max(abs(direct-profiles[[region]]$value))<1e-10)
        profiles[[region]]$value <- direct
      }
      for (area in c("tss","interior")) {
        label <- paste0("local_minus_",area)
        profiles[[label]] <- profile_difference(profiles$local,profiles[[area]])
      }
      for (location in names(profiles)) {
        observed <- profiles[[location]]
        model <- reference_fit(observed$value,meta,observed$boot)
        stamp <- cbind(key,scale=metric,area=location,assay=mark)
        effects[[length(effects)+1L]] <- cbind(stamp,model$row)
        library[[length(library)+1L]] <- cbind(stamp,meta[,.(key,condition,collection,sex)],score=observed$value)
        if (mark %in% c("early","adult")) models[[mark]][[location]] <- model
      }
    }
    for (area in marker_areas) {
      age <- reference_age(models$early[[area]],models$adult[[area]])
      stamp <- cbind(key,scale=metric,area=area,assay="adult_minus_early")
      effects[[length(effects)+1L]] <- cbind(stamp,age)
    }
  }
  list(estimates=rbindlist(effects,use.names=TRUE),library=rbindlist(library))
}
