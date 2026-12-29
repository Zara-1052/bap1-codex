# 47_progression/holdout.R
# Training uses one adult batch. Its two P12 control pools depend
# only on the early split. Use the remaining P12 controls for g_sep.
# This differs from switching all four groups at once in 47f.
prediction_halves <- function(halves,train,split) {
  a <- halves[[split+1L]][[1]]
  b <- halves[[split+1L]][[2]]
  if (train==2) {
    tmp <- a[3:4,]
    a[3:4,] <- b[3:4,]
    b[3:4,] <- tmp
  }
  stopifnot(all(a*b==0),all(rowSums(a)==1),all(rowSums(b)==1))
  list(train=a,test=b)
}

# Inputs have a row per locus and a column per pool. Each chemical
# measure has a companion, for example 5mCG alongside 5hmCG.
# The batch shift of controls is a separate negative outcome.
prediction_data <- function(y,z,weights) {
  t <- tcrossprod(y,weights$train)
  u <- tcrossprod(y,weights$test)
  second <- tcrossprod(z,weights$train)
  other <- tcrossprod(z,weights$test)
  cbind(constant=1,D=t[,"ac"]-t[,"yc"],g=t[,"ym"]-t[,"yc"],g_sep=u[,"ym"]-u[,"yc"],
        A=t[,"ac"],Y=t[,"yc"],A2=second[,"ac"],D2=second[,"ac"]-second[,"yc"],
        g2_sep=other[,"ym"]-other[,"yc"],A_sq=t[,"ac"]^2,A2_sq=second[,"ac"]^2,
        AA2=t[,"ac"]*second[,"ac"],train=t[,"am"]-t[,"ac"],control=u[,"ac"]-t[,"ac"],
        target=u[,"am"]-u[,"ac"])
}

# Regress the training genotype effect and the batch control shift
# on the same predictors. A column of ones supplies an intercept
# except in the explicit through-zero model. Cross-products of the
# test chromosome never enter the fitted normal equations.
predict_chromosomes <- function(values,ids,training_products,features,check_qr=FALSE) {
  response <- c("train","control")
  pred <- matrix(NA_real_,nrow(values),2L,dimnames=list(NULL,response))
  beta <- matrix(NA_real_,19L,length(features),dimnames=list(names(ids),features))
  for (chr in seq_along(ids)) {
    m <- training_products[[chr]]
    b <- solve(m[features,features,drop=FALSE],m[features,response,drop=FALSE])
    test <- ids[[chr]]
    pred[test,] <- values[test,features,drop=FALSE] %*% b
    beta[chr,] <- b[,1]
    if (check_qr && chr==9 && length(test)) {
      fit <- lm.fit(values[-test,features,drop=FALSE],values[-test,response,drop=FALSE])
      direct <- values[test,features,drop=FALSE] %*% fit$coefficients
      stopifnot(all(abs(direct-pred[test,,drop=FALSE])<=1e-6+1e-6*abs(direct)))
    }
  }
  stopifnot(all(is.finite(pred)))
  list(prediction=pred[,1],control=pred[,2],coefficients=beta)
}

# Denominators refer to all held-out positions in the same batch.
# Evaluate the prediction once with its own offset and once after
# centering both predictions and observations at their respective means.
population_sd <- function(x) sqrt(mean((x-mean(x))^2))
evaluate_predictions <- function(values,ids,models,contrasts,split) {
  pieces <- lapply(ids,function(i) crossprod(values[i,,drop=FALSE]))
  total <- Reduce("+",pieces)
  training <- lapply(pieces,function(h) total-h)
  target <- values[,"target"]
  denominator <- sum((target-mean(target))^2)
  q2 <- function(pred) 1-sum((pred-target)^2)/denominator
  centered_q2 <- function(pred) 1-sum(((pred-mean(pred))-(target-mean(target)))^2)/denominator
  estimates <- weights <- controls <- predictions <- list()
  for (model in names(models)) {
    fields <- models[[model]]
    if (model!="through_zero") fields <- c("constant",fields)
    check <- split==0 && model %in% c("joint_independent","chemistry_quadratic")
    fit <- predict_chromosomes(values,ids,training,fields,check)
    b <- fit$coefficients
    pred <- fit$prediction
    predictions[[model]] <- pred
    estimates[[model]] <- data.frame(model,q2=q2(pred),center_q2=centered_q2(pred),
      rms=sqrt(mean((pred-target)^2)),observed_mean=mean(target),observed_sd=population_sd(target),
      predicted_mean=mean(pred),predicted_sd=population_sd(pred),r=cor(pred,target),
      offset=if ("constant" %in% fields) mean(b[,"constant"]) else 0)
    weights[[model]] <- data.frame(model,feature=fields,mean=colMeans(b),
                                   low=apply(b,2,min),high=apply(b,2,max),row.names=NULL)
    if (model %in% c("maturation","chemistry","chemistry_quadratic","chemistry_dev")) {
      ctl <- fit$control
      controls[[model]] <- data.frame(model,control_shift=mean(values[,"control"]),observed=mean(target),
        control_q2=q2(ctl),control_center_q2=centered_q2(ctl),flipped_q2=q2(-ctl),
        predicted_sd=population_sd(ctl),expected_q2=q2(pred),r=cor(ctl,target))
    }
  }
  # A positive gain means the new model makes fewer squared errors.
  # Attribute this fixed difference to held-out chromosomes without
  # changing the training folds a second time.
  increments <- lapply(seq_len(nrow(contrasts)),function(k) {
    old <- contrasts$old[k]
    new <- contrasts$new[k]
    change <- (predictions[[old]]-target)^2-(predictions[[new]]-target)^2
    gain <- vapply(ids,function(i) sum(change[i]),0)
    names(gain) <- paste0("numerator_",1:19)
    data.frame(old,new,gain=sum(change)/denominator,positive=sum(gain>0),as.list(gain/denominator))
  })
  scores <- list(accuracy=dplyr::bind_rows(estimates),coefficients=dplyr::bind_rows(weights),
                 controls=dplyr::bind_rows(controls),increments=dplyr::bind_rows(increments))
  list(scores=scores,predictions=predictions)
}
