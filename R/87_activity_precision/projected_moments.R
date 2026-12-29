# 87_activity_precision/projected_moments.R
# Keep the individual assay dates separate until after the adjustment.
source("87_activity_precision/measurement_design.R")
# Symmetric inverse on the supported subspace, with the original
# 1e-11 relative eigenvalue tolerance for nuisance adjustment.
symmetric_inverse <- function(a) {
  e <- eigen(a,symmetric=TRUE)
  keep <- abs(e$values)>max(abs(e$values))*1e-11
  v <- e$vectors[,keep,drop=FALSE]
  v%*%(t(v)/e$values[keep])
}
# Return covariances after projecting all observed variables onto
# exactly the same controls. Subtracting a block before projection
# refits the adjustment after deleting that autosome.
residual_moments <- function(design,check=TRUE) {
  z <- design$controls
  centered <- sweep(z,2L,colMeans(z))
  scale <- sqrt(colMeans(centered^2))
  use <- scale>1e-10
  Z <- cbind(intercept=1,sweep(centered[,use,drop=FALSE],2L,scale[use],"/"))
  W <- cbind(design$marks,design$outcome)
  X <- cbind(Z,W)
  chr <- design$sites$chrom
  blocks <- setNames(lapply(autosomes,function(label) crossprod(X[chr==label,,drop=FALSE])),autosomes)
  full <- Reduce("+",blocks)
  fixed <- seq_len(ncol(Z))
  measured <- ncol(Z)+seq_len(ncol(W))
  project <- function(g) {
    explained <- g[measured,fixed]%*%symmetric_inverse(g[fixed,fixed])%*%g[fixed,measured]
    cov <- g[measured,measured]-explained
    .5*(cov+t(cov))/g[1,1]
  }
  all <- project(full)
  without <- lapply(blocks,function(part) project(full-part))
  residual <- NULL
  if (check) {
    residual <- qr.resid(qr(Z,tol=1e-11),W)
    stopifnot(max(abs(all-crossprod(residual)/nrow(W)))<1e-8)
  }
  list(grams=c(list(all=all),without),residual=residual)
}
# Equal weight per measurement within each variable. For a repeat
# product exclude a shared day even between two different marks.
# In the RNA-pair sensitivity two distinct RNA pairs remain eligible
# on the same date. There is no similar exception for other assays.
date_pairs <- function(key,terms,drop_day=NULL) {
  labels <- c(terms,paste0(terms,"_L"))
  use <- outer(labels,key$label,"==")
  if (!is.null(drop_day)) use[,key$day==drop_day] <- FALSE
  n <- rowSums(use)
  if (any(n<2L)) stop("Single measurement for ",labels[which(n<2L)[1]])
  average <- use/n
  rownames(average) <- labels
  rna <- endsWith(sub("_L$","",key$label),"R")
  distinct <- outer(key$day,key$day,"!=") |
           (outer(rna,rna,"&") & outer(key$pair,key$pair,"!="))
  fraction <- average%*%distinct%*%t(average)
  stopifnot(all(fraction>0))
  list(average=average,distinct=distinct,fraction=fraction)
}
# Include observed, between-date, half-corrected and activity-only
# alternatives. The last keeps all measured U-U covariance entries.
# There is no correction to the DNA outcomes.
assay_moments <- function(gram,pairs) {
  A <- pairs$average
  i <- seq_len(ncol(A))
  obs <- A%*%gram[i,i]%*%t(A)
  separate <- A%*%(gram[i,i]*pairs$distinct)%*%t(A)/pairs$fraction
  stopifnot(max(abs(separate-t(separate)))<1e-12)
  ub <- rownames(A) %in% c("U","U_L","u","u_L")
  other <- separate
  other[ub,ub] <- obs[ub,ub]
  forms <- list(observed=obs,halfway=.5*(obs+separate),activity=other)
  forms[["repeat"]] <- separate
  list(models=forms,xy=A%*%gram[i,-i,drop=FALSE],variance_y=diag(gram[-i,-i,drop=FALSE]))
}
