# 46_ring_dna/continuous_models.R
# Predict the two marker shifts and each DNA response with held-out
# chromosomes. Regress residual DNA on both residual marker shifts.
source("46_ring_dna/continuous_design.R")
source("shared/formats.R")
Sys.setenv(JOBLIB_MULTIPROCESSING="0")

# A quadratic ridge with no cross products. Estimate population SD
# only in training. Clip standardized values before adding their squares.
ridge_fold <- function(x,y,train) {
  fitted <- x[train,,drop=FALSE]
  center <- colMeans(fitted)
  scale <- sqrt(colMeans(sweep(fitted,2,center)^2))
  use <- scale>1e-8
  z <- sweep(x[,use,drop=FALSE],2,center[use])
  z <- sweep(z,2,scale[use],"/")
  z <- pmax(pmin(z,5),-5)
  terms <- cbind(z,z^2)
  # Center again for the unpenalized intercept, including the squares.
  design <- sweep(terms,2,colMeans(terms[train,,drop=FALSE]))
  fit <- design[train,,drop=FALSE]
  raw <- y[train,,drop=FALSE]
  mean <- colMeans(raw)
  gram <- crossprod(fit)
  diag(gram) <- diag(gram)+5
  factor <- chol(gram)
  score <- crossprod(fit,sweep(raw,2,mean))
  beta <- backsolve(factor,forwardsolve(t(factor),score))
  sweep(design[!train,,drop=FALSE]%*%beta,2,mean,"+")
}
# The histogram booster builds a separate squared-error model for each
# response. Preserve the fixed count of rounds and minimum leaf size.
tree_fold <- function(x,y,train) {
  model <- reticulate::import("sklearn.ensemble",convert=FALSE)
  np <- reticulate::import("numpy",convert=FALSE)
  training <- np$ascontiguousarray(x[train,,drop=FALSE])
  test <- np$ascontiguousarray(x[!train,,drop=FALSE])
  result <- matrix(NA_real_,sum(!train),ncol(y))
  for (j in seq_len(ncol(y))) {
    fit <- model$HistGradientBoostingRegressor(loss="squared_error",max_iter=110L,learning_rate=.08,
      max_depth=3L,max_leaf_nodes=8L,min_samples_leaf=50L,l2_regularization=1,
      early_stopping=FALSE,random_state=17425L)
    fit$fit(training,np$array(y[train,j]))
    result[,j] <- array_from_file(fit$predict(test))
  }
  result
}
predict_chromosomes <- function(x,y,fold,kind) {
  result <- matrix(NA_real_,nrow(y),ncol(y),dimnames=dimnames(y))
  stopifnot(all(is.finite(x)),all(is.finite(y)))
  for (j in 0:4) {
    train <- fold!=j
    stopifnot(min(sum(train),sum(!train))>50L)
    prediction <- if (kind=="tree") tree_fold(x,y,train) else ridge_fold(x,y,train)
    stopifnot(identical(dim(prediction),c(sum(!train),ncol(y))))
    result[!train, ] <- prediction
  }
  stopifnot(all(is.finite(result)))
  result
}
prediction_score <- function(y,fitted) 1-colSums((y-fitted)^2)/colSums(sweep(y,2,colMeans(y))^2)

# Chromosome intervals condition on the nuisance predictions. Holding
# them fixed, fit each regression after removing one autosome throughout.
two_slopes <- function(x,y,chrom) {
  design <- cbind(x,intercept=1)
  estimate <- function(i) {
    fit <- lm.fit(design[i,,drop=FALSE],y[i,,drop=FALSE])
    stopifnot(fit$rank==3L)
    fit$coefficients[1:2,,drop=FALSE]
  }
  b <- estimate(seq_along(chrom))
  leave <- vapply(paste0("chr",1:19),function(chr) as.vector(estimate(chrom!=chr)),numeric(length(b)))
  margin <- qt(.975,18)*sqrt(18/19*rowSums((leave-rowMeans(leave))^2))
  dim(margin) <- dim(b)
  list(b=b,lo=b-margin,hi=b+margin)
}

# Return fitted slopes, direct prediction scores and the original
# calibration subset of residuals. Retain all omitted site indices.
continuous_estimates <- function(x,population,job,kind) {
  vars <- continuous_variables(job$stage,job$source,job$select,endsWith(job$panel,"_gene"))
  eligible <- complete.cases(x[unlist(vars,use.names=FALSE)])
  i <- which(population & eligible)
  stopifnot(length(i)==job$n)
  a <- as.matrix(x[i,vars$x])
  p <- as.matrix(x[i,vars$marker])
  y <- as.matrix(x[i,vars$y])
  colnames(p) <- protein_names
  colnames(y) <- response_names
  fold <- x$fold[i]
  tag <- data.frame(job[c("panel","stage","source","select","evaluate")],model=kind,n=nrow(y),
           source_n=sum(population),U=vars$marker[1],R=vars$marker[2],predictors=ncol(a))
  fitted <- predict_chromosomes(a,cbind(p,y),fold,kind)
  protein <- p-fitted[,protein_names]
  dna <- y-fitted[,response_names]
  q <- two_slopes(protein,dna,x$chrom[i])
  scores <- prediction_score(y,fitted[,response_names])
  slopes <- list()
  for (name in protein_names) {
    residual <- protein[,name]
    sigma <- sqrt(mean((residual-mean(residual))^2))
    slopes[[name]] <- data.frame(tag,outcome=response_names,covariate=name,b=q$b[name, ],
             lo=q$lo[name, ],hi=q$hi[name, ],sd_input=sigma,b_perSD=q$b[name, ]*sigma,
             score=scores,residual_corr=as.vector(cor(residual,dna)),partial_corr=cor(protein)[1,2],
             row.names=NULL)
  }
  # Compare predictions on held-out data before and after adding each
  # protein. These scores are distinct from the two residual slopes.
  accuracy <- NULL
  if (job$source %in% c("all","earlier","split0","split1")) {
    extra_score <- function(name) {
      predictors <- cbind(a,p[,name,drop=FALSE])
      total <- y[,"total",drop=FALSE]
      f <- predict_chromosomes(predictors,total,fold,kind)
      as.numeric(prediction_score(total,f))
    }
    u <- extra_score("ub")
    r <- extra_score("ring")
    both <- extra_score(protein_names)
    accuracy <- data.frame(tag,state=unname(scores[1]),state_U=u,state_R=r,state_UR=both,
                            gain_R=both-u,gain_U=both-r)
  }
  residuals <- NULL
  if (kind=="tree" && job$panel %in% c("RING","H2A")) {
    residuals <- data.frame(x[i,c("chrom","row","center")],job[c("panel","stage","source","select","evaluate")],
                            fold,predicted_T=fitted[,"total"],protein,dna,row.names=NULL)
  }
  cat(kind,job$panel,job$stage,job$source,"test half",job$evaluate,"slopes",q$b[,1],"\n")
  list(slopes=dplyr::bind_rows(slopes),scores=accuracy,residuals=residuals,indices=i)
}
