# 82_spatial_matches/fit_responses.R
# Keep optimization separate from the comparison or choice of variables.
source("82_spatial_matches/response_design.R")
source("82_spatial_matches/entropy_balance.R")
# Include the same measurements on the calibration and test dates.
# The group with the most concentrated weights can have little support
# even when all four groups have similar averages on measured features.
summarize_match <- function(id,selected,model,probe,ridge=.003) {
  group <- selected$group
  idx <- selected$index
  terms <- NULL
  if (is.null(model)) {
    sizes <- table(group)
    w <- 1/as.numeric(sizes[group])
    mismatch <- 0
    iterations <- 0L
  } else {
    fit <- balance_arms(model[idx, ],group,ridge)
    w <- fit$weight
    mismatch <- max(fit$gap)
    iterations <- fit$iterations
    terms <- data.frame(term=names(model),max_gap=fit$gap,id,row.names=NULL)
  }
  checks <- weights <- list()
  for (arm in responses) {
    i <- which(group==arm)
    ww <- w[i]
    stopifnot(length(i)>0L,abs(sum(ww)-1)<1e-7,all(ww>=0))
    data <- as.matrix(probe[idx[i], ])
    signals <- drop(crossprod(ww,data))
    checks[[arm]] <- data.frame(id,group=arm,n=length(i),ess=1/sum(ww^2),peak_weight=max(ww),
         max_mismatch=mismatch,iterations,as.list(signals),row.names=NULL)
    weights[[arm]] <- data.frame(id,group=arm,row=selected$row[i],w=ww,row.names=NULL)
  }
  list(checks=dplyr::bind_rows(checks),w=dplyr::bind_rows(weights),terms=terms)
}
# Raw means give each selected peak equal influence within an arm.
# The control fit does not adjust for other mutant responses. The last
# model is a separate comparison conditional on concurrent chromatin changes.
fit_rotation <- function(mask,spec,fold,rot,rotation,inputs,selected,ridge=.003) {
  date <- date_features(rotation,inputs$mark,mask=="full")
  normal <- cbind(inputs$fixed[[fold+1L]],date$controls)
  models <- list(raw=NULL,control=normal)
  if (mask %in% c("main","distal")) models$other_response <- cbind(normal,inputs$changes)
  lapply(names(models),function(model) {
    id <- data.frame(mask,spec,model,rot,fold)
    summarize_match(id,selected,models[[model]],date$diagnostics,ridge)
  })
}
# Each of the ten populations has its own output directory. Repeating
# a single population requires no previously calculated optimizer result.
fit_comparison <- function(mask,spec,selection,rotations,folder,ridge=.003) {
  design <- balance_inputs(mask)
  label <- paste(mask,spec,sep="_")
  root <- file.path(folder,label)
  dir.create(root,recursive=TRUE,showWarnings=FALSE)
  members <- selection[selection$ref %in% design$row & selection[[spec]] %in% responses, ]
  named <- lapply(sort(unique(rotations$split)),function(split)
           selected_peaks(members,design$row,spec,split))
  names(named) <- sort(unique(rotations$split))
  results <- list()
  for (fold in 0:1) for (i in seq_len(nrow(rotations))) {
    rotation <- rotations[i, ]
    selected <- named[[as.character(rotation$split)]]
    z <- fit_rotation(mask,spec,fold,i-1L,rotation,design,selected,ridge)
    results <- c(results,z)
    if (i%%6==0) cat(label,"calibration half",fold,"through rotation",i-1L,"\n")
  }
  collect <- function(field) dplyr::bind_rows(lapply(results,"[[",field))
  for (field in c("checks","w","terms")) {
    result <- collect(field)
    saveRDS(result,file.path(root,paste0(field,".rds")))
    cat(label,field,nrow(result),"rows\n")
  }
  data.frame(mask,spec,models=length(results))
}
