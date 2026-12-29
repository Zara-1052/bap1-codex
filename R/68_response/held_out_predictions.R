# 68_response/held_out_predictions.R
# Predict local deviations in chromosome-disjoint folds. The
# outcome is the paired female and male departure from the observed
# mean in its own tile. The tile mean is never used as a predictor.
source("68_response/response_models.R")
chromosome_fold <- (0:18)%%5L+1L
prediction_fields <- c("base","plus_strand","increment")

# Average paired targets on *both* axes of the Gram matrix. Retain
# every control variable and both strand predictors unchanged.
paired_matrix <- function(m,terms) {
  ids <- c(terms,sex_responses)
  p <- length(terms)
  transform <- matrix(0,length(ids),p+length(responses),dimnames=list(ids,c(terms,responses)))
  diag(transform[terms,terms]) <- 1
  transform[sex_responses,responses] <- diag(length(responses))[rep(seq_along(responses),each=2L),]/2
  crossprod(transform,m[ids,ids]%*%transform)
}

# Compute test squared error directly from its cross-products.
# Only the training observations estimate beta. In each omission,
# remove that chromosome from whichever side actually contains it.
test_error <- function(train,test,predictors) {
  fit <- scaled_solve(train[predictors,predictors],train[predictors,responses])
  beta <- fit$coef
  adjustment <- test[predictors,predictors]%*%beta-2*test[predictors,responses]
  error <- diag(test[responses,responses])+colSums(beta*adjustment)
  stopifnot(min(error)>0)
  error
}
screen_prediction <- function(products,controls,exposure) {
  terms <- c(controls,exposure)
  stopifnot(length(products)==19L,length(controls)>0L)
  per_chromosome <- lapply(products,paired_matrix,terms=terms)
  folds <- lapply(1:5,function(k) Reduce("+",per_chromosome[chromosome_fold==k]))
  total <- Reduce("+",folds)
  scale <- matrix(0,20L,length(responses),dimnames=list(c("full",autosomes),responses))
  scale[1,] <- diag(total[responses,responses])
  for (j in 1:19) scale[j+1,] <- scale[1,]-diag(per_chromosome[[j]][responses,responses])
  stopifnot(min(scale)>0)
  loss0 <- loss1 <- 0*scale
  for (k in 1:5) {
    train_all <- total-folds[[k]]
    test_all <- folds[[k]]
    for (j in 0:19) {
      train <- train_all
      test <- test_all
      if (j>0L) {
        if (chromosome_fold[j]==k) test <- test-per_chromosome[[j]] else train <- train-per_chromosome[[j]]
      }
      loss0[j+1,] <- loss0[j+1,]+test_error(train,test,controls)
      loss1[j+1,] <- loss1[j+1,]+test_error(train,test,terms)
    }
  }
  # An increment of one means one more percentage point of total
  # local variation predicted in held-out chromosomes.
  result <- cbind(100*(1-loss0/scale),100*(1-loss1/scale),100*(loss0-loss1)/scale)
  colnames(result) <- as.vector(outer(responses,prediction_fields,paste,sep=":"))
  list(values=result,baseline=loss0,full=loss1,denominator=scale)
}
prediction_report <- function(predicted) {
  keys <- expand.grid(outcome=responses,model_score=prediction_fields,stringsAsFactors=FALSE)
  data.frame(keys,response_interval(lapply(predicted,"[[","values")))
}
