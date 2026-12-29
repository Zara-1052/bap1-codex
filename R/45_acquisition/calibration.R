# 45_acquisition/calibration.R
# Select and calibrate with disjoint controls. Every column in the
# prediction matrix is available before observing the evaluation pools.
source("45_acquisition/matching_age.R")
calibration_variables <- function(x,z,design) {
  features <- cbind(early=z$screen_early,adult=z$screen_adult,adult_h=z$screen_hmc,
    early_h=z$early_hmc,span=z$abs_screen,log_cg=log(z$n),log_ref=log(z$nref),
    gc=z$gc/500,visible=z$visible/500,loss=as.integer(z$screen<0))
  for (mark in c("total","hmc","cov")) {
    y <- as.matrix(x[paste0(mark,design-1L)])
    if (mark=="cov") y <- log(y/x$n)
    gap <- cbind(abs(y[,1]-y[,2]),abs(y[,3]-y[,4]))
    colnames(gap) <- paste0(mark,c("_early_difference","_adult_difference"))
    features <- cbind(features,gap)
    if (mark=="cov") features <- cbind(features,early_depth=rowMeans(y[,1:2]),adult_depth=rowMeans(y[,3:4]))
  }
  stopifnot(all(is.finite(features)))
  features
}
# A held-out sex contributes the four observed outcomes. The opposite
# sex supplies only calibration controls from the non-screening halves.
calibration_pools <- function(x,roles,sex) {
  measured <- roles$test[,sex]
  fit <- roles$test[c(1,3),3L-sex]
  if (anyDuplicated(c(roles$screen,fit,measured))) stop("Repeated pool assignment")
  response <- cbind(total=x[[paste0("total",fit[2]-1L)]],hmc=x[[paste0("hmc",fit[2]-1L)]],
                    P12_total=x[[paste0("total",fit[1]-1L)]])
  list(measured=measured,fit=fit,response=response)
}

# Linear, squared and pairwise terms, excluding the intercept.
quadratic_terms <- function(x) {
  columns <- lapply(seq_len(ncol(x)),function(i) {
    j <- i:ncol(x)
    product <- x[,j,drop=FALSE]*x[,i]
    colnames(product) <- paste(colnames(x)[i],colnames(x)[j],sep=":")
    product
  })
  do.call(cbind,c(list(x),columns))
}
# Fit ridge to the training chromosomes only. Population standard deviations
# are estimated inside each fold. The intercept is the response mean.
predict_ridge <- function(x,y,train,penalty=5) {
  x_train <- x[train,,drop=FALSE]
  center <- colMeans(x_train)
  x_train <- sweep(x_train,2,center)
  scale <- sqrt(colMeans(x_train^2))
  scale[scale==0] <- 1
  x_train <- sweep(x_train,2,scale,"/")
  x_test <- sweep(sweep(x[!train,,drop=FALSE],2,center),2,scale,"/")
  mean_y <- colMeans(y[train,,drop=FALSE])
  y_centered <- sweep(y[train,,drop=FALSE],2,mean_y)
  gram <- crossprod(x_train)
  diag(gram) <- diag(gram) + penalty
  factor <- chol(gram)
  coef <- backsolve(factor,forwardsolve(t(factor),crossprod(x_train,y_centered)))
  sweep(x_test %*% coef,2,mean_y,"+")
}

# A separate nonlinear sensitivity uses the original histogram tree model.
# R supplies every input, target, training fold, parameter and prediction row.
predict_controls <- function(features,y,chromosome,mode) {
  x <- if (mode=="quadratic") quadratic_terms(features) else features
  result <- matrix(NA_real_,nrow(y),ncol(y),dimnames=dimnames(y))
  if (mode=="trees") {
    ensemble <- reticulate::import("sklearn.ensemble",convert=FALSE)
    np <- reticulate::import("numpy",convert=FALSE)
  }
  # Chromosome indices in the source were zero based.
  for (fold in 0:4) {
    train <- (chromosome-1L) %% 5L != fold
    if (mode=="quadratic") {
      result[!train, ] <- predict_ridge(x,y,train)
    } else {
      stopifnot(mode=="trees")
      for (j in seq_len(ncol(y))) {
        model <- ensemble$HistGradientBoostingRegressor(max_iter=80L,learning_rate=.1,
          max_leaf_nodes=15L,min_samples_leaf=90L,l2_regularization=1,early_stopping=FALSE,random_state=90317L)
        model$fit(np$ascontiguousarray(x[train, ]),np$array(y[train,j]))
        result[!train,j] <- array_from_file(model$predict(np$ascontiguousarray(x[!train, ])))
      }
    }
  }
  stopifnot(all(is.finite(result)))
  result
}

# The primary strata depend on predicted control levels and span only.
# Retain real measurements of evaluation pools and their higher moments
# for diagnosing differences that remain after weighting.
calibration_outcomes <- function(x,z,assignment,predicted) {
  fields <- c("n","nref","gc","visible","screen_adult","screen_hmc","abs_screen","screen_early",
              "early_hmc","ring_gain","ub_gain","atac_gain","atac_loss","ring_tested","ub_tested",
              "mc_P12","hmc_P12","total_P12")
  b <- z[fields]
  for (mark in c("mc","hmc","total")) {
    held <- as.matrix(x[paste0(mark,assignment$measured-1L)])
    a <- held[,1]
    f <- held[,2]
    u <- held[,3]
    v <- held[,4]
    changes <- list(P12_ctrl=a,P12_mut=f,adult_ctrl=u,adult_mut=v,
                    P12=f-a,adult=v-u,normal=u-a,mut_age=v-f,interaction=v-f-u+a)
    b[paste(mark,names(changes),sep="_")] <- changes
  }
  b$adult_down5 <- b$total_adult < -5
  b$adult_up5 <- b$total_adult > 5
  for (name in colnames(predicted)) {
    b[[paste0("cal_",name)]] <- assignment$response[,name]
    b[[paste0("pred_",name)]] <- predicted[,name]
  }
  b$pred_span <- abs(predicted[,"total"]-predicted[,"P12_total"])
  b$held_span <- abs(b$total_normal)
  for (name in c("total_adult_ctrl","hmc_adult_ctrl")) {
    b[[paste0(name,"_sq")]] <- b[[name]]^2
    steps <- if (name=="total_adult_ctrl") c(20,40,60,80) else c(10,20,30,40)
    for (step in steps) b[[paste0(name,"_above",step)]] <- b[[name]] > step
  }
  b
}
calibration_bins <- function(data,fields,step) {
  code <- numeric(nrow(data))
  for (field in fields) {
    width <- switch(field,gc=50,visible=100,step)
    digit <- if (field=="n") findInterval(data$n,c(6,8,10,15,25,50)) else floor(data[[field]]/width)
    stopifnot(diff(range(digit))<128)
    code <- 128*code + digit - min(digit)
  }
  match(code,sort(unique(code)))
}
