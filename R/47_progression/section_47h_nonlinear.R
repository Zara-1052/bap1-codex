# 47_progression/section_47h_nonlinear.R
# Does a weak linear projection of total modification hide a curve?
# Unit: a region held out with its chromosome in the other batch.
# Inputs: 47d observed percentages and 47g pool definitions.
# Outputs: 47_progression/tables/{nonlinear,curve_summary}.tsv,
# spline_knots.tsv.gz and curve_chr9.tsv. Working directory: research/R
# Rscript 47_progression/section_47h_nonlinear.R

suppressPackageStartupMessages(library(dplyr))
source("47_progression/measurements.R")
source("47_progression/holdout.R")
source("shared/precision.R")
tables <- "47_progression/tables"
folder <- "47_progression/measurements"
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)
halves <- age_halves()
autosomes <- paste0("chr",1:19)
labels <- c("linear","hinge","spline","spline_early","both_changes","separate_ages")

# 1. Fit cubic splines with seven training quantiles. Continue the
# spacing at each boundary for three additional knots. Use the edge
# value for test observations beyond the training range. The final
# basis column is omitted because the fit includes an intercept.
spline_basis <- function(x,train) {
  p <- (100*(0:6*(1/6)))/100
  base <- quantile(x[train],p,names=FALSE,type=7)
  stopifnot(all(diff(base)>0))
  knots <- c(base[1]-3:1*(base[2]-base[1]),base,base[7]+1:3*(base[7]-base[6]))
  clamped <- pmin(pmax(x,base[1]),base[7])
  design <- splines::splineDesign(knots,clamped,ord=4)
  stopifnot(max(abs(rowSums(design)-1))<1e-12)
  list(design=design[,1:8],knots=base)
}

# 2. Compare the same training outcomes across six predictor sets.
# Ridge penalizes the coefficients, leaving the mean unpenalized.
ridge_predict <- function(x,y,test,penalty) {
  training <- x[!test,,drop=FALSE]
  center <- colMeans(training)
  z <- sweep(training,2,center)
  response <- y[!test]
  b <- crossprod(z,response-mean(response))
  U <- chol(crossprod(z)+diag(penalty,ncol(x)))
  beta <- backsolve(U,forwardsolve(t(U),b))
  drop(mean(response)+sweep(x[test,,drop=FALSE],2,center) %*% beta)
}

# 3. Use both P12 mutant halves to estimate the early effect. Four
# splits cover the four ways to choose a female and a male control
# for the early age reference. None of those two controls enters g.
predict_curves <- function(y,z,chrom,batch,partition) {
  w <- prediction_halves(halves,batch,partition)
  train <- tcrossprod(y,w$train)
  test <- tcrossprod(y,w$test)
  D <- train[,"ac"]-train[,"yc"]
  D2 <- drop(z %*% w$train["ac",])-drop(z %*% w$train["yc",])
  g <- (train[,"ym"]+test[,"ym"])/2-test[,"yc"]
  source <- train[,"am"]-train[,"ac"]
  target <- test[,"am"]-test[,"ac"]
  vectors <- list(age=D,early=g,age2=D2,adult=train[,"ac"],young=train[,"ac"]-D)
  pred <- matrix(NA_real_,length(D),length(labels),dimnames=list(NULL,labels))
  boundaries <- list()
  for (chr in autosomes) {
    held <- chrom==chr
    if (!any(held)) next
    sets <- lapply(vectors,spline_basis,train=!held)
    basis <- lapply(sets,"[[","design")
    knots <- t(vapply(sets,"[[",numeric(7),"knots"))
    boundaries[[chr]] <- data.frame(held=chr,feature=names(sets),knots,row.names=NULL)
    design <- list(linear=cbind(D),hinge=cbind(D,pmax(0,D)),spline=basis$age,
                   spline_early=cbind(basis$age,basis$early),
                   both_changes=cbind(basis$age,basis$early,basis$age2),
                   separate_ages=cbind(basis$adult,basis$young,basis$early))
    for (model in labels) {
      penalty <- if (model %in% c("linear","hinge")) 1e-6 else 1
      pred[held,model] <- ridge_predict(design[[model]],source,held,penalty)
    }
  }
  stopifnot(all(is.finite(pred)))
  scores <- data.frame(model=labels,test_batch=3-batch,control_split=partition,n=length(D),
    q2=1-colMeans((pred-target)^2)/mean((target-mean(target))^2),
    rho=apply(pred,2,cor,y=target,method="spearman"),
    sign_negative=sum(D<0),mean_if_development_negative=mean(target[D<0]),
    mean_if_development_positive=mean(target[D>0]),row.names=NULL)
  list(scores=scores,knots=bind_rows(boundaries),example=data.frame(D,D2,g,source,target,pred))
}

# 4. Keep one fully labeled set of predictions for inspection.
# The other comparisons retain every knot and score by split.
one_measure <- function(panel,metric) {
  data <- readRDS(file.path(folder,paste0(panel,".rds")))
  x <- get_dna(data,panel,metric)
  records <- knots <- list()
  for (batch in 1:2) for (partition in c(0,4,8,12)) {
    result <- predict_curves(x$value,x$companion,x$regions$chrom,batch,partition)
    if (panel=="grid" && metric=="total" && batch==1 && partition==0) {
      ninth <- x$regions$chrom=="chr9"
      example <- cbind(x$regions[ninth,c("id","chrom","start","end")],result$example[ninth,])
      print(head(example))
      write_precise(example,file.path(tables,"curve_chr9.tsv"))
    }
    key <- paste(batch,partition)
    records[[key]] <- data.frame(panel,metric,result$scores)
    knots[[key]] <- data.frame(panel,metric,test_batch=3-batch,control_split=partition,result$knots)
  }
  cat(panel,metric,"scored in both batches\n")
  list(scores=bind_rows(records),knots=bind_rows(knots))
}
analyses <- expand.grid(metric=c("hmc","total","share"),panel=c("genes","long","grid"),stringsAsFactors=FALSE)
fits <- parallel::mclapply(seq_len(nrow(analyses)),function(i)
  one_measure(analyses$panel[i],analyses$metric[i]),mc.cores=workers,mc.preschedule=FALSE)
stopifnot(all(vapply(fits,is.list,TRUE)))
scores <- bind_rows(lapply(fits,"[[","scores"))
knots <- bind_rows(lapply(fits,"[[","knots"))
averages <- scores %>% group_by(panel,metric,model,test_batch) %>%
  summarise(across(c(n,q2,rho),mean),.groups="drop")
print(filter(averages,panel=="grid",metric=="total"))
write_precise(scores,file.path(tables,"nonlinear.tsv"))
write_precise(averages,file.path(tables,"curve_summary.tsv"))
write_precise(knots,file.path(tables,"spline_knots.tsv.gz"))
cat("Nonlinear sensitivity results in",tables,"\n")
