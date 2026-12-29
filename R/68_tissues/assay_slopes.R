# 68_tissues/assay_slopes.R
# Fit sequence effects and cross-assay correlations using the same
# set of sites. A chromosome is removed from every series together.
source("68_tissues/shared_assays.R")
# Refit the primary and negative predictors singly and jointly.
# Once the inner six bases are fixed, only A and B still vary.
assay_designs <- function(method) {
  if (method=="same_8mer") return(list())
  if (method=="same_6mer") return(list(common=c("A","B")))
  if (method=="same_4mer") return(list(common=c("TM","A","B","D1")))
  other <- c("A","B","D1",if (method=="within_tile") c("gc","extra_cg"))
  single <- c("TM","A","E1","shifted_TM")
  c(setNames(as.list(single),paste0("marginal_",single)),
      list(common=c("TM",other),formation=c("E1",other),titration=c("E1","E2",other)))
}
# A contrast must subtract two estimates from the same assay grid.
# Keep the H and depth comparisons in separate blocks.
assay_effects <- function(m,method) {
  values <- list()
  if (method %in% c("within_tile","same_dyad")) values$mean <- m$mean[response_names]/m$sums[1]
  if (method=="same_dyad") values$strong_TM <- m$strong[response_names]/m$sums[3]
  designs <- assay_designs(method)
  for (name in names(designs)) {
    terms <- designs[[name]]
    x <- m$cov[terms,terms,drop=FALSE]
    y <- m$cov[terms,response_names,drop=FALSE]
    if (kappa(x,exact=TRUE)>=1e5) stop("Unstable assay design ",method," ",name)
    beta <- solve(x,y)
    for (term in setdiff(terms,c("gc","extra_cg"))) {
      id <- if (length(terms)==1L) name else paste(name,term,sep="_")
      values[[id]] <- beta[term,]
    }
  }
  results <- list()
  for (id in names(values)) {
    channels <- matrix(values[[id]],nrow=2,byrow=TRUE,dimnames=list(types,assays))
    results[[id]] <- cbind(channels,WTminusTKO=channels[,"WT.ESC"]-channels[,"TetTKO.ESC"],
        neuron_minus_ont=channels[,"WT.Neuron"]-channels[,"mice"])
  }
  results
}
# Correlations here compare the strand H differences remaining
# after centering on the indicated sequence within each chromosome.
assay_correlations <- function(m) {
  ids <- paste0("H_",assays)
  cov <- m$cov[ids,ids]
  pairs <- combn(assays,2)
  a <- paste0("H_",pairs[1,])
  b <- paste0("H_",pairs[2,])
  ab <- cov[cbind(a,b)]
  s <- diag(cov)
  cbind(correlation=ab/sqrt(s[a]*s[b]),covariance_pp2=ab/m$sums[1])
}

# Return all full and omitted result vectors for one screen.
compare_assays <- function(products,method) {
  stopifnot(length(products)==19L)
  total <- Reduce(sum_products,products)
  rows <- list()
  for (i in 0:19) {
    m <- if (i==0L) total else Map("-",total,products[[i]])
    estimates <- assay_effects(m,method)
    if (length(estimates)) {
      keys <- expand.grid(channel=types,sample=colnames(estimates[[1]]),estimand=names(estimates),
                          stringsAsFactors=FALSE)
      values <- unlist(estimates,use.names=FALSE)
    } else {
      keys <- NULL
      values <- numeric()
    }
    if (method %in% c("same_4mer","same_6mer","same_8mer")) {
      pairs <- combn(assays,2)
      correlations <- assay_correlations(m)
      labels <- data.frame(a=rep(pairs[1,],2),b=rep(pairs[2,],2),
                              measure=rep(colnames(correlations),each=ncol(pairs)))
      values <- c(values,as.vector(correlations))
    } else labels <- NULL
    rows[[i+1L]] <- values
  }
  list(estimates=keys,correlations=labels,values=do.call(rbind,rows))
}
