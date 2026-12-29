# 29_visibility/within_levels.R
# Position effects require summing within each gene before
# subtraction. Use compensated sums to match the grouping arithmetic
# for tied observations. Position order within a gene stays fixed.
source("29_coding/block_measurements.R")
source("29_visibility/fragment_visibility.R")
within_gene <- function(x,id) {
  if (anyNA(id)) stop("A gene identifier is missing from the within-gene comparison")
  group <- match(id,unique(id))
  size <- tabulate(group)
  index <- sequence(size)
  stopifnot(identical(group,rep(seq_along(size),size)))
  total <- error <- matrix(0,length(size),ncol(x))
  for (i in seq_len(max(size))) {
    rows <- which(index==i)
    g <- group[rows]
    contribution <- x[rows,,drop=FALSE]-error[g,,drop=FALSE]
    value <- total[g,,drop=FALSE]+contribution
    error[g,] <- (value-total[g,,drop=FALSE])-contribution
    total[g,] <- value
  }
  x-(total/size)[group,,drop=FALSE]
}
# The original means use the individual log2 values, in sample
# order. Keep the short reductions in double precision so tied
# ranks survive averaging and subtraction.
condition_levels <- function(x,id=NULL) {
  n <- ncol(x)%/%2L
  arm <- function(i) Reduce("+",lapply(i,function(j)x[,j]))/n
  values <- cbind(ctrl=arm(seq_len(n)),mut=arm(n+seq_len(n)))
  if (!is.null(id)) values <- within_gene(values,id)
  cbind(values,mut_minus_ctrl=values[,2L]-values[,1L])
}
# The 4,001-bp summit window has a CPM offset. Internal
# blocks use fragments per kb per million and their own offset.
level_scale <- function(y,depth,d) {
  per_million <- sweep(y*1e6,2L,depth,"/")
  block <- d$population=="gene_interior"
  per_million[block,] <- per_million[block,]*(1000/d$bp[block])
  historical_log(per_million+ifelse(block,.025,.25))
}
# Model curvature and the interaction between hidden fraction
# and GC content before centering within gene. A chromosome
# indicator enters only after that centering.
level_covariates <- function(d) {
  z <- d[,.(hidden,GC,CG=log1p(CG*1000),location,length=log(bp))]
  for (key in names(z)) if (uniqueN(z[[key]])>2L) {
    x <- z[[key]]
    z[,(paste0(key,"_2")):=x^2]
    z[,(paste0(key,"_3")):=x^3]
  }
  z[,gc_mask:=GC*hidden]
  matrix <- as.matrix(z)
  if (d$population[1L]=="gene_interior") matrix <- within_gene(matrix,d$id)
  chromosomes <- sort(unique(d$chrom),method="radix")
  indicators <- 1*outer(d$chrom,chromosomes[-1L],"==")
  colnames(indicators) <- chromosomes[-1L]
  list(unadjusted=matrix[,integer(),drop=FALSE],visibility=matrix[,c("hidden","hidden_2","hidden_3")],
       sequence=cbind(matrix,indicators))
}
# Rerank on retained positions after each omission. Ties
# receive their average rank. Project all assays on the same
# columns and scale residuals to unit Euclidean norm.
residual_ranks <- function(ranks,design) {
  z <- sweep(ranks,2L,colMeans(ranks),"-")
  if (ncol(design)) {
    features <- sweep(design,2L,colMeans(design),"-")
    sd <- sqrt(colMeans(features^2))
    use <- sd>1e-10
    x <- sweep(features[,use,drop=FALSE],2L,sd[use],"/")
    z <- qr.resid(qr(x,tol=1e-11),z)
  }
  size <- sqrt(colSums(z*z))
  stopifnot(min(size)>0)
  sweep(z,2L,size,"/")
}
level_interval <- function(profile) {
  observed <- profile[1L]
  omit <- profile[-1L]
  n <- length(omit)
  width <- qt(.975,n-1L)*sqrt((n-1L)/n*sum((omit-mean(omit))^2))
  data.table(rho=observed,chr_low=observed-width,chr_high=observed+width,
             min_drop=min(omit),max_drop=max(omit))
}
