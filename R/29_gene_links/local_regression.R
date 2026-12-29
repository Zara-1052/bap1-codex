# 29_gene_links/local_regression.R
# Regress a readout on two changes in H3K36, after projecting
# the same adjustment columns out of both sides of the model.
source("29_gene_links/regional_context.R")
effect_names <- c("broad","extra","broad_minus_extra","broad_corr","extra_corr","broad_minus_extra_corr")
local_slopes <- function(library_changes,outcomes,design) {
  n <- nrow(design)
  r <- dim(library_changes)[2L]
  stopifnot(nrow(outcomes)==n,dim(library_changes)[1L]==n,r>1L)
  projection <- qr(design,tol=1e-12)
  if (projection$rank!=ncol(design)) stop("Rank-deficient adjustment in the selected sites")
  # At fixed sites and assays, subtract the fitted adjustment
  # effects separately for every exposure and outcome column.
  adjusted <- qr.resid(projection,matrix(library_changes,nrow=n))
  y <- qr.resid(projection,outcomes)
  x <- array(adjusted,dim=c(n,r,2L))
  u <- cbind(broad=rowMeans(x[,,1L]),extra=rowMeans(x[,,2L]))
  moment <- crossprod(u)
  numerator <- crossprod(u,y)

  # Paired measurements contain within-site variation across
  # pairs. Remove the within-site cross-product divided by r(r-1)
  # from the moment of pair means. Equivalently, replace averages
  # of all products with averages using distinct pair numbers.
  differences <- cbind(as.vector(x[,,1L]-u[,1L]),as.vector(x[,,2L]-u[,2L]))
  signal <- moment-crossprod(differences)/(r*(r-1L))
  direct <- (r^2*moment-crossprod(matrix(x,ncol=2L)))/(r*(r-1L))
  if (max(abs(signal-direct))>=1e-8) stop("Distinct-pair products disagree")
  if (min(eigen(signal,symmetric=TRUE,only.values=TRUE)$values)<=0)
    stop("No positive-definite signal estimate")
  raw <- solve(moment,numerator)
  corrected <- solve(signal,numerator)
  effects <- rbind(raw,raw[1L,]-raw[2L,],corrected,corrected[1L,]-corrected[2L,])
  rownames(effects) <- effect_names
  list(slopes=effects,reliability=diag(signal)/diag(moment),condition=kappa(signal,exact=TRUE),
       moment=moment,signal=signal,numerator=numerator)
}
# Leave out whole chromosomes and refit both residual projections and
# the two-predictor model. Standardization uses the original full sample.
chromosome_slopes <- function(lib,y,x,chrom) {
  groups <- sort(unique(chrom),method="radix")
  k <- length(groups)
  full <- local_slopes(lib,y,x)
  leave <- array(NA_real_,dim=c(k,dim(full$slopes)),
                 dimnames=c(list(groups),dimnames(full$slopes)))
  for (j in seq_along(groups)) {
    keep <- chrom!=groups[j]
    leave[j,,] <- local_slopes(lib[keep,,,drop=FALSE],y[keep,,drop=FALSE],x[keep,,drop=FALSE])$slopes
  }
  se <- apply(leave,c(2L,3L),function(v)sqrt((k-1L)/k*sum((v-mean(v))^2)))
  half <- qt(.975,k-1L)*se
  matrix_order <- function(v) as.vector(t(v))
  rows <- data.table(target=rep(colnames(y),length(effect_names)),effect=rep(effect_names,each=ncol(y)),
         n=nrow(x),nchrom=k,slope=matrix_order(full$slopes),se=matrix_order(se),
         lo=matrix_order(full$slopes-half),hi=matrix_order(full$slopes+half),
         omit_low=matrix_order(apply(leave,c(2L,3L),min)),omit_high=matrix_order(apply(leave,c(2L,3L),max)),
         broad_reliability=full$reliability[1L],extra_reliability=full$reliability[2L],condition=full$condition)
  list(rows=rows,leave=leave,full=full)
}
