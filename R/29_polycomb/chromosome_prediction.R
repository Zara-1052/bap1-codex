# 29_polycomb/chromosome_prediction.R
# Use the same test rows for every model of a given kind. This chapter
# only compares genomic transfer within the measured animals.
source("29_polycomb/active_loci.R")
prediction_tables <- function(population,kind,version) {
  specs <- readRDS(file.path(prediction_root,"predictors.rds"))
  features <- specs[[if (population!="active") "tree" else kind]]
  targets <- if (kind=="tree") c("me3_d","focal_d") else
                              c("me3_d","focal_d","me3_a_d","me3_b_d","me3_ld")
  sites <- prediction_data(population,version)
  required <- unique(c(unlist(features),targets))
  included <- complete.cases(sites[,required,with=FALSE])
  folds <- sites[,.(landmark,chrom,held)]
  labels <- autos[autos %in% sites$chrom[included & !sites$held]]
  folds[,included:=included]
  folds[,ridge_fold:=ifelse(held,NA_character_,chrom)]
  folds[,tree_fold:=(match(chrom,labels)-1L)%%4L+1L]
  if (population=="active") {
    expected <- fread(file.path(prediction_root,"folds.tsv"),na.strings=c("NA",""))
    stopifnot(identical(folds$landmark,expected$landmark),identical(folds$included,expected$included),
              identical(folds$tree_fold,expected$tree_fold),identical(folds$ridge_fold,expected$ridge_fold))
  }
  # Refit a sensitivity only where one or more selected columns changed.
  # Keep the unchanged model names alongside the refit results.
  affected <- names(features)
  if (version!="recorded") {
    baseline <- prediction_data(population,"recorded")
    stopifnot(identical(sites$landmark,baseline$landmark))
    changed <- required[vapply(required,function(k) !identical(sites[[k]][included],
                                                               baseline[[k]][included]),TRUE)]
    affected <- names(features)[vapply(features,function(v) any(v %in% changed),TRUE)]
  }
  list(training=sites[included & !held],holdout=sites[included & held],folds=folds,
       blocks=folds[included & !held][[if (kind=="tree") "tree_fold" else "ridge_fold"]],
       features=features,targets=targets,affected=affected)
}

# The final fit uses all training chromosomes and predicts the untouched
# five chromosomes. Internal folds always omit entire chromosomes too.
test_partitions <- function(blocks,study) {
  if (study=="holdout") return(list(held=rep(FALSE,length(blocks))))
  keys <- sort(unique(blocks),method="radix")
  setNames(lapply(keys,function(x) blocks==x),keys)
}
prediction_for_model <- function(data,name,study,fit) {
  variables <- data$features[[name]]
  train <- data$training
  evaluate <- if (study=="holdout") data$holdout else train
  x <- as.matrix(train[,variables,with=FALSE])
  y <- as.matrix(train[,data$targets,with=FALSE])
  test <- as.matrix(evaluate[,variables,with=FALSE])
  storage.mode(x) <- storage.mode(y) <- storage.mode(test) <- "double"
  stopifnot(all(is.finite(x)),all(is.finite(y)),all(is.finite(test)))
  predictions <- matrix(NA_real_,nrow(test),ncol(y),dimnames=list(NULL,data$targets))
  for (omitted in test_partitions(data$blocks,study)) {
    assess <- if (study=="holdout") rep(TRUE,nrow(test)) else omitted
    stopifnot(!any(evaluate$chrom[assess] %in% train$chrom[!omitted]))
    predictions[assess,] <- fit(x[!omitted,,drop=FALSE],y[!omitted,,drop=FALSE],test[assess,,drop=FALSE])
  }
  stopifnot(all(is.finite(predictions)))
  predictions
}

# Q2 uses the test set mean as the null prediction. Within-chromosome
# contributions keep that *same* mean. All calculations below retain
# binary64 precision, even where the old chromosome report used float32.
prediction_summary <- function(data,name,study,predictions) {
  observed <- if (study=="holdout") data$holdout else data$training
  scores <- by_chrom <- list()
  for (target in data$targets) {
    y <- observed[[target]]
    yhat <- predictions[,target]
    residual <- y-yhat
    sst <- (y-mean(y))^2
    scores[[target]] <- data.table(model=name,outcome=target,n=length(y),nf=length(data$features[[name]]),
        q2=1-sum(residual^2)/sum(sst),rho=cor(y,yhat,method="spearman"),mae=mean(abs(residual)))
    by_chrom[[target]] <- data.table(chrom=observed$chrom,observed=y,squared_error=residual^2,centered=sst)[,
        .(model=name,outcome=target,n=.N,sse=sum(squared_error),sst=sum(centered),
          sum=sum(observed),ss=sum(observed^2)),by=chrom]
  }
  colnames(predictions) <- paste(name,data$targets,sep="__")
  list(scores=rbindlist(scores),by_chrom=rbindlist(by_chrom),predictions=as.data.table(predictions))
}

# Preserve the fitted population, values at each site, model variables
# and chromosome contributions as separate, inspectable data frames.
collect_predictions <- function(data,study,models) {
  x <- if (study=="holdout") data$holdout else data$training
  keys <- c("landmark","chrom",data$targets)
  trace <- do.call(cbind,c(list(x[,..keys]),unname(lapply(models,"[[","predictions"))))
  list(scores=rbindlist(lapply(models,"[[","scores")),by_chrom=rbindlist(lapply(models,"[[","by_chrom")),
       traces=trace)
}
