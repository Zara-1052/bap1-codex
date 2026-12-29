# 19_long_genes/forecast_models.R
# Training and test calculations for sections 19j and 19l. All folds omit
# one entire chromosome and standardize each variable on training genes only.
source("19_long_genes/regions.R")
source("shared/measurements.R")
outcomes <- c("share","total","mc","hmc")
population_variance <- function(x) {
  centered <- sweep(x,2,colMeans(x),"-")
  colMeans(centered^2)
}
# Use row-major double-precision sums for the two-pass correction used
# in the study. Tree gains can tie closely enough that a change to the
# last bit of a standardized response changes a split.
standardize_training <- function(x,train) {
  np <- reticulate::import("numpy",convert = FALSE)
  sum_columns <- function(x) as.numeric(reticulate::py_to_r(np$sum(np$ascontiguousarray(x),axis = 0L)))
  training <- x[train, ,drop = FALSE]
  n <- nrow(training)
  mean <- sum_columns(training)/n
  residual <- sweep(training,2,mean,"-")
  variance <- (sum_columns(residual*residual)-sum_columns(residual)^2/n)/n
  sd <- sqrt(variance)
  sd[sd == 0] <- 1
  list(values = sweep(sweep(x,2,mean,"-"),2,sd,"/"),mean = mean,sd = sd)
}

# Follow explicit tree thresholds in R. The compiled tree stores double
# thresholds, but its input features use float32. Nodes use zero-based
# indices and -1 for an absent child. Return one terminal node per gene.
terminal_node <- function(tree,test) {
  feature <- as.integer(reticulate::py_to_r(tree$feature))+1L
  threshold <- as.numeric(reticulate::py_to_r(tree$threshold))
  left <- as.integer(reticulate::py_to_r(tree$children_left))+1L
  right <- as.integer(reticulate::py_to_r(tree$children_right))+1L
  node <- rep(1L,nrow(test))
  repeat {
    active <- which(left[node] > 0L)
    if (!length(active)) break
    current <- node[active]
    low <- test[cbind(active,feature[current])] <= threshold[current]
    node[active] <- ifelse(low,left[current],right[current])
  }
  node
}

# Use the original compiled Extra Trees implementation to generate random
# split candidates and fit 96 multi-output regression trees. Each tree
# sees all training rows. A node tests random cuts on 75% of the features
# and favors the largest reduction in pooled squared error over the four
# standardized responses. Leaves need at least 10 training genes.
# R traverses each tree and averages its fitted leaf values. Recompute
# each leaf from its assigned training genes in the first tree of every fold.
fit_extra_trees <- function(x,y,train,seed = 57624L,n_trees = 96L) {
  ensemble <- reticulate::import("sklearn.ensemble",convert = FALSE)
  forest <- ensemble$ExtraTreesRegressor(n_estimators = n_trees,min_samples_leaf = 10L,
    max_features = .75,n_jobs = 1L,random_state = seed,bootstrap = FALSE,criterion = "squared_error")
  forest$fit(x[train, ,drop = FALSE],y[train, ,drop = FALSE])
  test <- float32(x[!train, ,drop = FALSE])
  prediction <- matrix(0,nrow(test),ncol(y))
  for (j in seq_len(n_trees)) {
    tree <- forest$estimators_[[j-1L]]$tree_
    nodes <- terminal_node(tree,test)
    # A tree with no valid split has one root leaf. Preserve its matrix dimensions.
    means <- matrix(reticulate::py_to_r(tree$value),ncol = ncol(y))
    if (j == 1L) {
      assigned <- terminal_node(tree,float32(x[train, ,drop = FALSE]))
      observed <- rowsum(y[train, ,drop = FALSE],assigned)
      n <- tabulate(assigned,nbins = nrow(means))
      leaves <- as.integer(rownames(observed))
      stopifnot(all(n[leaves] >= 10L),max(abs(observed/n[leaves]-means[leaves, ])) < 1e-10)
    }
    prediction <- prediction+means[nodes, ,drop = FALSE]
  }
  prediction/n_trees
}

# Ridge fits the four targets using the same design. Penalize only slopes,
# by 0.01 times the number of training genes. The intercept is unpenalized.
fit_ridge <- function(x,y,train) {
  a <- x[train, ,drop = FALSE]
  b <- y[train, ,drop = FALSE]
  center_x <- colMeans(a)
  center_y <- colMeans(b)
  a <- sweep(a,2,center_x,"-")
  b <- sweep(b,2,center_y,"-")
  precision <- crossprod(a)+diag(.01*nrow(a),ncol(a))
  root <- chol(precision)
  beta <- backsolve(root,forwardsolve(t(root),crossprod(a,b)))
  sweep(sweep(x[!train, ,drop = FALSE],2,center_x,"-") %*% beta,2,center_y,"+")
}

predict_by_chromosome <- function(x,y,chrom,method) {
  result <- matrix(NA_real_,nrow(x),ncol(y),dimnames = list(NULL,colnames(y)))
  for (chr in autosomes) {
    train <- chrom != chr
    if (all(train)) next
    predictors <- standardize_training(x,train)
    response <- standardize_training(y,train)
    estimate <- switch(method,ridge = fit_ridge(predictors$values,response$values,train),
                        trees = fit_extra_trees(predictors$values,response$values,train))
    result[!train, ] <- sweep(sweep(estimate,2,response$sd,"*"),2,response$mean,"+")
  }
  stopifnot(all(is.finite(result)))
  result
}

# Improvement in prediction error on the identical held-out rows. Score
# each chromosome on its own response variance. For the interval omit one
# chromosome at a time from the evaluation set, retaining the predictions.
prediction_gain <- function(base,full,y,chrom) {
  delta <- (base-y)^2-(full-y)^2
  effect <- function(i) colMeans(delta[i, ,drop = FALSE])/population_variance(y[i, ,drop = FALSE])
  overall <- effect(seq_len(nrow(y)))
  stopifnot(all(table(factor(chrom,levels = autosomes)) >= 5))
  by_chrom <- t(vapply(autosomes,function(chr) effect(chrom == chr),numeric(ncol(y))))
  omitted <- t(vapply(autosomes,function(chr) effect(chrom != chr),numeric(ncol(y))))
  half <- qt(.975,18)*sqrt(18/19*colSums(sweep(omitted,2,colMeans(omitted),"-")^2))
  list(overall = overall,by_chrom = by_chrom,omitted = omitted,half = half)
}
