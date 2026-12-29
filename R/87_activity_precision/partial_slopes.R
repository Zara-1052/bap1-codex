# 87_activity_precision/partial_slopes.R
# Estimate the slope after conditioning on the other marks. Leave a
# result undefined if the proposed covariance is not feasible.
source("87_activity_precision/projected_moments.R")
fit_associations <- function(covariance,xy,variance_y,terms) {
  joint <- rbind(cbind(covariance,xy),c(xy,variance_y))
  remaining <- length(terms)
  answer <- data.frame(term=terms,min_eigen=NA_real_,condition=NA_real_,valid=FALSE,r2=NA_real_,
      slope=NA_real_,partial_r=NA_real_,delta=NA_real_,variance_x=NA_real_,covariance=NA_real_,std_effect=NA_real_)
  if (any(diag(joint)<=0)) return(answer)
  scale <- sqrt(diag(joint))
  eig <- eigen(joint/tcrossprod(scale),symmetric=TRUE,only.values=TRUE)$values
  answer$min_eigen <- min(eig)
  if (min(eig)<=1e-8) return(answer)
  answer$condition <- max(eig)/min(eig)
  answer$valid <- TRUE

  # Conditional on every other variable, the covariance of a predictor
  # and the outcome is the inverse of their two-row precision block.
  precision <- solve(joint)
  last <- nrow(precision)
  answer$r2 <- 1-1/(precision[last,last]*variance_y)
  estimate <- vapply(seq_len(remaining),function(i) {
    use <- c(i,last)
    v <- solve(precision[use,use])
    slope <- v[1,2]/v[1,1]
    c(slope=slope,partial_r=v[1,2]/sqrt(v[1,1]*v[2,2]),
      delta=v[1,2]^2/(v[1,1]*variance_y),variance_x=v[1,1],
      covariance=v[1,2],std_effect=slope*sqrt(v[1,1]))
  },numeric(length(statistics)))
  answer[statistics] <- as.data.frame(t(estimate))
  answer
}
# Each change and each level requires at least two measurements.
# Date omission does not remove observations from the DNA outcome.
droppable_dates <- function(design) {
  if (!design$omit_day) return(character())
  label <- design$key$label
  day <- design$key$day
  dates <- sort(unique(day))
  dates[vapply(dates,function(drop)
    all(table(factor(label[day!=drop],levels=unique(label)))>=2L),TRUE)]
}
coefficient_rows <- function(design,moments,omit) {
  y <- colnames(design$outcome)
  rows <- list()
  for (method in names(moments$models)) for (j in seq_along(y)) {
    estimate <- fit_associations(moments$models[[method]],moments$xy[,j],moments$variance_y[j],design$terms)
    rows[[length(rows)+1L]] <- data.frame(model=design$model,n=nrow(design$sites),omit,method,target=y[j],
                                          estimate,row.names=NULL)
  }
  dplyr::bind_rows(rows)
}
# Direct checks use the observed-data residuals. Date exclusion can
# also be expressed by enumerating pairs, without the averaging matrix.
verify_projection <- function(design,residual,pairs,measured) {
  n <- ncol(design$marks)
  x <- residual[,seq_len(n),drop=FALSE]
  y <- residual[,-seq_len(n),drop=FALSE]
  mean_x <- x%*%t(pairs$average)
  beta <- qr.coef(qr(mean_x),y)
  solved <- solve(measured$models$observed,crossprod(mean_x,y)/nrow(x))
  raw <- crossprod(x)/nrow(x)
  actual <- measured$models[["repeat"]]
  explicit <- matrix(NA_real_,nrow(actual),ncol(actual))
  for (i in seq_len(nrow(actual))) for (j in seq_len(ncol(actual))) {
    ok <- outer(pairs$average[i, ]>0,pairs$average[j, ]>0,"&") & pairs$distinct
    explicit[i,j] <- mean(raw[ok])
  }
  index <- match("U",rownames(pairs$average))
  rest <- qr(mean_x[,-index,drop=FALSE])
  u <- qr.resid(rest,mean_x[,index])
  v <- qr.resid(rest,y)
  simple <- rbind(drop(crossprod(u,v))/sum(u^2),drop(cor(u,v)))
  model <- vapply(seq_len(ncol(y)),function(j) {
    row <- fit_associations(measured$models$observed,crossprod(mean_x,y[,j])[,1]/nrow(x),
                            sum(y[,j]^2)/nrow(x),design$terms)
    c(row$slope[index],row$partial_r[index])
  },numeric(2L))
  checks <- data.frame(model=design$model,qr=max(abs(beta-solved)),
          explicit=max(abs(actual-explicit)),partial=max(abs(simple-model)))
  stopifnot(checks$qr<1e-8,checks$explicit<1e-10,checks$partial<1e-8)
  checks
}
# A compact, exact record of the ordered arrays receiving the
# adjustments. The fingerprint includes the numerical values only.
record_matrices <- function(design,stage) {
  sha <- function(x) digest::digest(writeBin(as.vector(t(x)),raw(),size=8L,endian="little"),
                                    algo="sha256",serialize=FALSE)
  label <- function(x) paste(colnames(x),collapse=" ")
  data.frame(model=paste(stage,design$model,sep="_"),n=nrow(design$sites),
      x=sha(design$controls),marks=sha(design$marks),y=sha(design$outcome),
      cols=label(design$controls),measure=label(design$marks),outcomes=label(design$outcome))
}
