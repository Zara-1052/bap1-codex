# 87_activity_precision/alternative_noise.R
# Replace only the accessibility block. Products with other marks
# already exclude the same collection date.
source("87_activity_precision/atac_variation.R")
alternative_moments <- function(gram,analysis,pairs) {
  measured <- assay_moments(gram,pairs)
  obs <- measured$models$observed
  separate <- measured$models[["repeat"]]
  o <- c(analysis$atac,paste0(analysis$atac,"_L"))
  k <- analysis$n_dna
  start <- ncol(analysis$marks)+k
  j <- (start+1L):nrow(gram)
  noise <- noise_estimate(gram[j,j,drop=FALSE],length(analysis$atac),analysis$signs)
  day <- keep <- separate
  day[o,o] <- obs[o,o]-noise
  keep[o,o] <- obs[o,o]
  variants <- list(measured=obs)
  variants[["repeat"]] <- separate
  variants$ATAC_dates <- day
  variants$ATAC_observed <- keep
  list(models=variants,xy=measured$xy[,seq_len(k),drop=FALSE],
       variance_y=measured$variance_y[seq_len(k)],noise=noise)
}

# Remove each predictor in turn. The smallest eigenvector identifies
# a combination with impossible variance when its eigenvalue is
# negative. Its overall sign is arbitrary.
diagnose_covariance <- function(model,method,cov) {
  if (any(diag(cov)<=0)) return(data.frame(model,method,key="negative variance",
                   min_eigen=NA_real_,component=NA_real_,without_key=NA_real_))
  corr <- cov/tcrossprod(sqrt(diag(cov)))
  spectral <- eigen(corr,symmetric=TRUE)
  n <- nrow(cov)
  omit <- vapply(seq_len(n),function(j)
     min(eigen(corr[-j,-j],symmetric=TRUE,only.values=TRUE)$values),0)
  data.frame(model,method,key=rownames(cov),min_eigen=min(spectral$values),
             component=spectral$vectors[,n],without_key=omit)
}

# Move continuously from the cross-date covariance toward the
# within-date alternative. For 'separate' there is no whole-peak U,
# so retain validity and R² without a whole-peak slope.
interpolate_activity <- function(analysis,values) {
  cross <- values$models[["repeat"]]
  change <- values$models$ATAC_dates-cross
  rows <- list()
  for (fraction in (0:20)/20) {
    candidate <- cross+fraction*change
    for (j in seq_len(analysis$n_dna)) {
      fit <- fit_associations(candidate,values$xy[,j],values$variance_y[j],analysis$terms)
      i <- match("U",fit$term)
      if (is.na(i)) {
        i <- 1L
        fit[1,statistics] <- NA_real_
      }
      rows[[length(rows)+1L]] <- data.frame(model=analysis$model,frac=fraction,
              target=colnames(values$xy)[j],fit[i,setdiff(names(fit),"term")],row.names=NULL)
    }
  }
  dplyr::bind_rows(rows)
}
