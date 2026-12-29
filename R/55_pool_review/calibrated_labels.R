# 55_pool_review/calibrated_labels.R
# Predict the normal state in the unused sex. Training changes
# with the screen, the target control label and the omitted fold.
source("55_pool_review/pool_assignments.R")

# Four screening columns, in young F/M then adult F/M order, supply
# a mean and an absolute discrepancy at each age. For depth use the
# log2 number of observed cytosine reads per common CpG.
calibration_design <- function(x,screen) {
  fields <- list()
  for (mode in c("total","hmc","cov")) {
    values <- as.matrix(x[paste0(mode,screen-1L)])
    if (mode=="cov") values <- log2(values/x$n)
    for (age in c("P12","adult")) {
      j <- if (age=="P12") 1L else 3L
      fields[[paste(mode,age,"mean",sep="_")]] <- (values[,j]+values[,j+1L])/2
      fields[[paste(mode,age,"difference",sep="_")]] <- abs(values[,j]-values[,j+1L])
    }
  }
  z <- as.matrix(data.frame(fields,x[c(sequence_features[1:4],assays)]))
  stopifnot(ncol(z)==20L,all(is.finite(z)))
  # All 210 upper-triangle products include the 20 squares.
  squares <- lapply(seq_len(ncol(z)),function(j) {
    group <- j:ncol(z)
    v <- z[,j]*z[,group,drop=FALSE]
    colnames(v) <- paste(colnames(z)[j],colnames(z)[group],sep="*")
    v
  })
  cbind(z,do.call(cbind,squares))
}

# For efficiency solve all six target columns for T, then H, as
# simultaneous independent right-hand sides. Only two targets at a
# time will be consulted in any subsequent weighting calculation.
crossfit_state <- function(x,discovery,targets) {
  design <- calibration_design(x,discovery)
  target <- as.matrix(x[c(paste0("total",targets-1L),paste0("hmc",targets-1L))])
  prediction <- matrix(NA_real_,nrow(x),ncol(target),dimnames=list(NULL,colnames(target)))
  chr <- match(x$chrom,autosomes)
  folds <- (chr-1L)%%5+1L
  stopifnot(ncol(design)==230L,!anyNA(folds),!any(discovery %in% targets))
  models <- list()
  for (fold in 1:5) {
    test <- folds==fold
    train <- design[!test,]
    center <- colMeans(train)
    train <- sweep(train,2,center,"-")
    spread <- sqrt(colMeans(train^2))
    spread[spread<1e-10] <- 1
    train <- sweep(train,2,spread,"/")
    y <- target[!test,]
    average <- colMeans(y)
    y <- sweep(y,2,average,"-")
    # A ridge of five applies to slopes on the training scale.
    # Center the response separately in each calibration library.
    gram <- crossprod(train)+diag(5,ncol(train))
    root <- chol(gram)
    beta <- backsolve(root,forwardsolve(t(root),crossprod(train,y)))
    dimnames(beta) <- list(colnames(design),colnames(target))
    hold <- sweep(sweep(design[test,],2,center,"-"),2,spread,"/")
    prediction[test,] <- sweep(hold%*%beta,2,average,"+")
    models[[fold]] <- list(center=center,spread=spread,mean=average,beta=beta)
  }
  stopifnot(all(is.finite(prediction)))
  list(predictions=prediction,models=models)
}
balance_labels <- function(p,sequence,kr) {
  colnames(p) <- c("p12","adult","p12_h","adult_h")
  squares <- p^2
  colnames(squares) <- paste0(colnames(p),"_square")
  features <- cbind(p,squares,t_pair=p[,1]*p[,2],h_pair=p[,3]*p[,4],
                     p12_joint=p[,1]*p[,3],adult_joint=p[,2]*p[,4],sequence)
  bins <- chemistry_bins(p)
  balance <- stratified_overlap(features,kr,bins)
  if (balance$diagnostics$status!="supported") {
    print(balance$diagnostics)
    stop("Compare weights and common strata before interpreting this estimate")
  }
  list(weights=balance$weights,features=features,cells=bins,case=kr,diagnostics=balance$diagnostics)
}
