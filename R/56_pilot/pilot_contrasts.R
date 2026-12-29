# 56_pilot/pilot_contrasts.R
# Each fitted quantity preserves one observation per measured mouse.
# Estimates are averaged within the same omission. The two P12 labels
# reuse an adult so their spread is a sensitivity to the selection.
source("56_pilot/pilot_regression.R")
pilot_read <- function(mode,group,folder="fits") {
  readRDS(file.path(pilot_folder,folder,paste0(mode,"__",group,".rds")))
}
pilot_bounds <- function(values) {
  # Dimensions are response, full plus omissions and early selection.
  # Baseline groups have a single selection.
  mean <- apply(values,c(1,2),mean)
  omitted <- mean[,-1,drop=FALSE]
  width <- qt(.975,18)*sqrt(18/19*rowSums((omitted-rowMeans(omitted))^2))
  data.frame(value=mean[,1],lo=mean[,1]-width,hi=mean[,1]+width,
     split_low=apply(values[,1,,drop=FALSE],1,min),split_high=apply(values[,1,,drop=FALSE],1,max))
}
pilot_report <- function(fit) {
  screens <- screen_suffix(fit$group)
  mice <- overall <- paired <- list()
  for (name in names(fit$estimates)) {
    value <- fit$estimates[[name]]
    design <- value$design[c("metric","response")]
    n <- value$n
    rows <- nrow(design)
    info <- data.frame(mode=fit$mode,group=fit$group,comparison=name)
    # Extract one animal with both dimensions retained, including
    # the single-suffix case. Mutants 3391 and 3201 occur in that order
    # in biological pairs but in reverse order in the coverage files.
    sample <- function(j) array(value$values[,,,j],c(rows,20L,length(screens)))
    for (j in 1:4) for (k in seq_along(screens)) {
      d <- data.frame(info,sample=pilot_ids[j],screen=screens[k],adult_holdout=pilot_batch[j],n=n[1,k,j])
      if (!is.null(value$counts)) {
        counts <- value$counts[,k,j]
        stopifnot(sum(counts[1:3])==n[1,k,j])
        d <- data.frame(d,higher=counts[1],lower=counts[2],tied=counts[3],plus=counts[4])
      }
      mice[[length(mice)+1L]] <- data.frame(d[rep(1,rows),],design,value=value$values[,1,k,j],row.names=NULL)
    }
    pair1 <- sample(4)-sample(1)
    pair2 <- sample(3)-sample(2)
    ctrl <- (sample(1)+sample(2))/2
    mut <- (sample(4)+sample(3))/2
    delta <- (pair1+pair2)/2
    stopifnot(max(abs(delta-mut+ctrl))<1e-8)
    sizes <- setNames(vapply(1:4,function(j) min(n[1,,j]),0.0),paste0("n_",pilot_ids))
    summary <- function(label,array) {
      d <- data.frame(info,result=label,t(sizes))
      data.frame(d[rep(1,rows),],design,pilot_bounds(array),row.names=NULL)
    }
    contrast <- summary("mutant_minus_control",delta)
    contrast$pair1 <- apply(pair1[,1,,drop=FALSE],1,mean)
    contrast$pair2 <- apply(pair2[,1,,drop=FALSE],1,mean)
    overall[[name]] <- dplyr::bind_rows(contrast,summary("control",ctrl),summary("mutant",mut))
    paired[[name]] <- dplyr::bind_rows(summary("pair1",pair1),summary("pair2",pair2))
  }
  list(mice=dplyr::bind_rows(mice),effects=dplyr::bind_rows(overall),genotypes=dplyr::bind_rows(paired))
}
