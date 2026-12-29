# 29_within_rna/historical/numeric_weights.R
# The fitting scale and pivoting algorithm follow 29e5, here for
# pair differences stored by row. The arithmetic in a least-squares
# step can affect the signs of near-zero gene contrasts downstream.
source("29_within_rna/position_estimates.R")
source("29_coding/nominate_blocks.R")
np <- reticulate::import("numpy",convert=FALSE)
sm <- reticulate::import("statsmodels.api",convert=FALSE)
qr_solver <- reticulate::import("scipy.linalg",convert=FALSE)$qr
expit <- reticulate::import("scipy.special",convert=FALSE)$expit
original_sum <- function(x) as.numeric(reticulate::py_to_r(np$sum(as.numeric(x))))

# Use row-contiguous sums for moments of the within-gene design.
# The centered second moment subtracts the squared centering residual.
# Constant columns are retained until the rank-revealing QR step.
original_fit <- function(orientation,design) {
  totals <- function(x) array_from_file(np$sum(np$ascontiguousarray(x),axis=0L))
  n <- nrow(design)
  centered <- sweep(design,2L,totals(design)/n,"-")
  spread <- sqrt((totals(centered^2)-totals(centered)^2/n)/n)
  spread[spread==0] <- 1
  scaled <- sweep(centered,2L,spread,"/")
  qr <- qr_solver(np$ascontiguousarray(scaled),pivoting=TRUE,mode="economic")
  rank <- sum(abs(diag(array_from_file(qr[[1L]])))>1e-8)
  kept <- array_from_file(qr[[2L]])[seq_len(rank)]+1L
  model <- cbind(1,scaled[,kept,drop=FALSE])
  # The unpenalized binomial response is one when the higher
  # chromatin response occurs closer to the transcription start.
  X <- np$asfortranarray(model)
  logit <- sm$GLM(np$array(as.numeric(orientation)),X,family=sm$families$Binomial())
  fit <- logit$fit(maxiter=120L,tol=1e-10)
  stopifnot(reticulate::py_to_r(fit$converged))
  p <- array_from_file(expit(np$dot(X,fit$params)))
  upper <- orientation*(1-p)
  lower <- (!orientation)*p
  if (min(original_sum(upper),original_sum(lower))<1e-7) stop("No overlap in orientation")
  upper <- upper/original_sum(upper)
  lower <- lower/original_sum(lower)
  imbalance <- max(abs(crossprod(upper-lower,scaled)))
  weight <- (upper+lower)/2
  stopifnot(imbalance<1e-5,1/sum(weight^2)>=100L,abs(sum(weight[orientation])-.5)<1e-8)
  list(weight=weight,kept=colnames(design)[kept],imbalance=imbalance)
}

# Nominate the positions afresh from 29c15. Construct every signed
# feature in R using the correct field order for the two drivers.
# The 29c handoff included one floating-point TSV write and read.
original_pairs <- function(profiles,driver) {
  d <- profiles$blocks
  n <- if (driver=="k36") length(k36_roles()) else length(halves)
  terms <- if (driver=="k36")
    c("midpoint","GC","CG","hidden","unresolved","bp","first","last") else
    c("midpoint","bp","GC","CG","hidden","unresolved","first","last")
  fitted <- list()
  for (j in seq_len(n)) {
    plan <- nominate_blocks(profiles,"internal",driver,j)
    h <- plan$pair$h
    l <- plan$pair$l
    orientation <- h<l
    x <- features(d,terms,plan$control)
    signed <- x[pmin(h,l),,drop=FALSE]-x[pmax(h,l),,drop=FALSE]
    result <- original_fit(orientation,signed)
    weight <- reparse_decimal(data.frame(weight=result$weight))$weight
    label <- if (driver=="k36") as.character(j-1L) else names(halves)[j]
    fitted[[j]] <- data.table(id=d$id[h],high=d$block[h],low=d$block[l],h=h,l=l,
       weight=weight,unrounded=result$weight,split=label,
       selected_gap=plan$assigned[h]-plan$assigned[l],held_gap=plan$validation[h]-plan$validation[l],
       maximum_smd=result$imbalance,columns=paste(result$kept,collapse=","))
  }
  combined <- rbindlist(fitted)
  if (driver=="k36") combined[,split:=as.integer(split)]
  combined
}
