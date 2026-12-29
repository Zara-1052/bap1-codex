# 60_composition/transfer_weights.R
# Six-class marker strength and overlap weights. 60q2 shows one matched set.
# From research/R run   Rscript 60_composition/section_60q2_context_matching.R

source("60_composition/library_grid.R")
major <- cell_types[1:6]
# Keep the same covariate order as in the original logistic model.
granule_reference <- function(tiles,train) {
  m <- as.matrix(tiles[paste(major,train,"m",sep = "_")])
  n <- as.matrix(tiles[paste(major,train,"n",sep = "_")])
  measured <- rowSums(n >= 8L) == length(major)
  pooled <- (rowSums(m)+.75)/(rowSums(n)+1)
  profiles <- (m+5*pooled)/(n+5)
  colnames(profiles) <- major
  difference <- Reduce("+",lapply(2:6,function(i) profiles[,i]))/5-profiles[,1]
  list(measured = measured,profiles = profiles,difference = difference)
}
activity_design <- function(tiles,profile,difference) {
  log_cg <- log(tiles$n)
  gc <- tiles$gc
  square <- profile^2
  colnames(square) <- paste0(major,"_sq")
  cbind(profile,square,gc,gc_sq = gc^2,log_cg,log_cg_sq = log_cg^2,
        difference_sq = difference^2,difference_gc = difference*gc,difference_log_cg = difference*log_cg,
        granule_log_cg = profile[,1]*log_cg,log_cg_gc = log_cg*gc)
}

# Minimize mean logistic loss + alpha/(2*n) times squared slopes.
# Use Newton steps with a Cholesky solve and backtracking. The intercept
# remains unpenalized. Require both a small gradient and a small decrement.
fit_activity <- function(design,active,alpha = .005,tolerance = 1e-9,max_iterations = 80L) {
  n <- nrow(design)
  center <- colMeans(design)
  x <- sweep(design,2,center,"-")
  spread <- sqrt(colMeans(x^2))
  spread[spread == 0] <- 1
  x <- cbind(sweep(x,2,spread,"/"),intercept = 1)
  p <- ncol(x)
  lambda <- c(rep(alpha/n,p-1L),0)
  beta <- setNames(numeric(p),colnames(x))
  loss <- function(eta,beta) mean(pmax(eta,0)+log1p(exp(-abs(eta)))-active*eta)+sum(lambda*beta^2)/2
  derivative <- function(eta,beta) drop(crossprod(x,(plogis(eta)-active)/n))+lambda*beta
  eta <- numeric(n)
  sigma <- 1/2048
  history <- list()
  for (iteration in seq_len(max_iterations)) {
    probability <- plogis(eta)
    score <- derivative(eta,beta)
    curvature <- crossprod(x,x*(probability*(1-probability)/n))
    diag(curvature) <- diag(curvature)+lambda
    factor <- chol(curvature)
    step <- backsolve(factor,forwardsolve(t(factor),-score))
    direction <- drop(x %*% step)
    armijo <- sigma*sum(score*step)
    previous <- loss(eta,beta)
    accepted <- FALSE
    for (attempt in 0:20) {
      fraction <- 2^(-attempt)
      trial <- beta+fraction*step
      predictor <- eta+fraction*direction
      change <- loss(predictor,trial)-previous
      new_score <- derivative(predictor,trial)
      small <- attempt == 0L && abs(armijo) <= tolerance && max(abs(new_score)) <= tolerance
      stable <- abs(change) <= abs(previous)*16*.Machine$double.eps && armijo < 0 &&
                sum(new_score*step) <= (2*sigma-1)*armijo/sigma
      if (change <= fraction*armijo || small || stable) {
        accepted <- TRUE
        break
      }
    }
    if (!accepted) stop("No descending step at iteration ",iteration)
    beta <- trial
    eta <- predictor
    decrement <- sum(step*drop(curvature %*% step))/2
    history[[iteration]] <- data.frame(iteration,backtracks = attempt,max_gradient = max(abs(new_score)),
                                       decrement,loss = previous+change)
    if (max(abs(new_score)) <= tolerance && decrement <= tolerance) break
  }
  if (iteration >= max_iterations) stop("Check logistic convergence")
  p_active <- plogis(drop(x %*% beta))
  # Use 1−p on active positions and p on quiet positions. Normalize each
  # side by its own mass before estimating balance or a biological contrast.
  a <- ifelse(active,1-p_active,0)
  b <- ifelse(active,0,p_active)
  w <- rbind(active = a/sum(a),comparison = b/sum(b))
  difference <- drop(crossprod(w[1, ]-w[2, ],x[,1:(p-1L),drop = FALSE]))
  imbalance <- max(abs(difference))
  if (imbalance >= .005) stop("Insufficient overlap on ",names(difference)[which.max(abs(difference))])
  list(weights = w,imbalance = imbalance,history = do.call(rbind,history),
       parameters = data.frame(term = names(beta),center = c(center,NA),scale = c(spread,NA),
                                coefficient = beta,after = c(difference,NA),row.names = NULL))
}
