# 85_region_review/standardized_ridge.R
# Explicit standardization followed by ridge. In 80h the training
# sums of squares instead rescaled the diagonal penalty.
source("85_region_review/proportional_response.R")
# Convert a named set of smaller and larger predictor lists to the
# pairing used to compare test losses. Keep actual column names.
model_pair <- function(name,smaller,larger) {
  stopifnot(all(smaller %in% larger),length(larger)>length(smaller),
            !anyDuplicated(smaller),!anyDuplicated(larger))
  data.frame(comparison=name,smaller=paste(sort(smaller,method="radix"),collapse=","),
             larger=paste(sort(larger,method="radix"),collapse=","))
}
read_review_design <- function(label) {
  values <- read_review("refit_sets")
  values[[label]]
}
# The same training observations define every predictor mean, SD,
# response mean and penalty, including for the smaller models.
train_standardized <- function(x,y,held,models,penalty) {
  data <- x[!held,,drop=FALSE]
  center <- colMeans(data)
  centered <- sweep(data,2L,center)
  scale <- sqrt(colMeans(centered^2))
  scale[scale==0] <- 1
  train <- sweep(centered,2L,scale,"/")
  response <- y[!held,,drop=FALSE]
  means <- colMeans(response)
  response <- sweep(response,2L,means)
  gram <- crossprod(train)
  cross <- crossprod(train,response)
  alpha <- penalty*nrow(train)
  regularized <- gram+diag(alpha,ncol(gram))
  beta <- lapply(models,function(fields) {
    U <- chol(regularized[fields,fields,drop=FALSE])
    b <- backsolve(U,forwardsolve(t(U),cross[fields,,drop=FALSE]))
    dimnames(b) <- list(fields,colnames(y))
    b
  })
  list(center=center,scale=scale,means=means,penalty=alpha,beta=beta)
}
predict_standardized <- function(x,model) {
  standardized <- sweep(sweep(x,2L,model$center),2L,model$scale,"/")
  lapply(model$beta,function(beta) {
    improvement <- standardized[,rownames(beta),drop=FALSE]%*%beta
    sweep(improvement,2L,model$means,"+")
  })
}

# One model per distinct feature set and training chromosome group.
# Denominators use the complete cohort mean, frozen for all omissions.
regional_loss <- function(x,y,held,sets,penalty) {
  fit <- train_standardized(x,y,held,sets,penalty)
  forecasts <- predict_standardized(x[held,,drop=FALSE],fit)
  observed <- y[held,,drop=FALSE]
  loss <- vapply(forecasts,function(p) colSums((p-observed)^2),numeric(ncol(y)))
  variance <- colSums(sweep(observed,2L,colMeans(y))^2)
  list(fit=fit,loss=loss,variance=variance)
}
score_change <- function(a,b,variance) {
  total <- sum(variance)
  before <- 1-sum(a)/total
  after <- 1-sum(b)/total
  delta <- after-before
  benefit <- a-b
  omission <- (sum(benefit)-benefit)/(total-variance)
  half <- qt(.975,18)*sqrt(18*mean((omission-mean(omission))^2))
  data.frame(before,after,delta,genome_lo=delta-half,genome_hi=delta+half,better=sum(benefit>0))
}
