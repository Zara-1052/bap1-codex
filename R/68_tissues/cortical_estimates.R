# 68_tissues/cortical_estimates.R
# Each result column represents a named outcome under a single
# model. Recompute contrasts on the same split and omitted chromosome.
source("68_tissues/paired_tissues.R")
estimate_tissue <- function(m,kind) {
  n <- m["level","weight"]
  stopifnot(n>0)
  results <- list(mean=m["level",tissue_names]/n)
  other <- c("A","B","D1",if (kind=="dyad") c("gc","extra_cg"))
  models <- list(common=c("TM",other),formation=c("E1",other),marginal="TM",negative="shifted_TM")
  for (model in names(models)) {
    terms <- models[[model]]
    gram <- m[terms,terms,drop=FALSE]
    cross <- m[terms,tissue_names,drop=FALSE]
    if (kappa(gram,exact=TRUE)>=1e4) stop("Unstable tissue design ",model)
    slopes <- solve(gram,cross)
    results[[paste(model,terms[1],sep="_")]] <- slopes[1,]
    if (model=="common") results$common_A <- slopes["A",]
  }
  do.call(rbind,results)
}
# Each list element stores one screen's estimates with the first
# row for the full data and the other 19 for chromosome omissions.
omitted_tissues <- function(ids,index,products,kind) {
  by_chr <- setNames(products[ids],index$chrom[ids])
  stopifnot(!anyDuplicated(names(by_chr)))
  full <- Reduce("+",by_chr)
  first <- estimate_tissue(full,kind)
  values <- lapply(autosomes,function(chr) {
    if (is.null(by_chr[[chr]])) return(as.vector(first))
    as.vector(estimate_tissue(full-by_chr[[chr]],kind))
  })
  result <- rbind(as.vector(first),do.call(rbind,values))
  colnames(result) <- as.vector(outer(rownames(first),colnames(first),paste,sep=":"))
  result
}
# Match a single fixed definition (00) with each of the four split
# comparisons when necessary. Do not treat duplicate uses as replicates.
tissue_gap <- function(x,y) {
  if (length(x)==1L && length(y)==4L) x <- setNames(rep(x,4L),names(y))
  if (length(y)==1L && length(x)==4L) y <- setNames(rep(y,4L),names(x))
  stopifnot(identical(names(x),names(y)))
  Map("-",x,y)
}
tissue_report <- function(values,version,kind,group) {
  labels <- colnames(values[[1]])
  estimate <- sub(":.*","",labels)
  measure <- sub(".*:","",labels)
  result <- data.frame(version,kind,group,estimate,measure,summarize_screens(values))
  if (version=="neuron") result <- result[!measure %in% c("ESC_H","TKO_H"),]
  if (kind=="strand") result <- result[!startsWith(result$measure,"Li_"),]
  result
}
