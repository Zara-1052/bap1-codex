# 57_em/linked_profiles.R
# Common-site comparisons use the same panel order on both strands.
# A total at a site is calculated within the external animal first.
source("57_em/strand_moments.R")
partner_names <- c("B_WT","B_mut","B_delta","other_WT","other_later","other_delta")
external_levels <- function(registry) {
  rate <- function(calls) {
    n <- calls[,,,2]
    x <- 100*calls[,,,1]/n
    x[n==0] <- NA_real_
    x
  }
  he <- rate(registry$WGBS)
  tab <- rate(registry$TAB)
  li <- rate(registry$Li39)
  nano <- registry$nano
  valid <- nano[,,,1]+nano[,,,2]+nano[,,,3]
  combine <- function(x) x[,c(1,3),]+x[,c(2,4),]
  depth <- combine(valid)
  total <- 100*combine(nano[,,,1]+nano[,,,2])/depth
  h <- 100*combine(nano[,,,1])/depth
  total[depth==0] <- h[depth==0] <- NA_real_
  # WGBS and TAB have separate denominators. Keep negative estimates
  # of their difference. They reveal measurement noise at low coverage.
  values <- list(He=he,Li=li,He_H=tab,He_T_minus_H=he-tab,nano=total,nano_H=h,nano_M=total-h)
  counts <- list(He=registry$WGBS[,,,2],Li=registry$Li39[,,,2],He_H=registry$TAB[,,,2],nano=valid)
  minima <- lapply(counts,function(n) Reduce(pmin,as.data.frame(matrix(n,nrow=nrow(n)))))
  list(level=values,minimum=minima)
}

# Return cross-products per site and the observed means with all
# refits. A motif means a written 8-mer, keeping reverse complements
# distinct. The model with six scores includes both shifted controls.
study_products <- function(design,y,chrom,word,detail=FALSE) {
  g <- omit_products(chrom_products(cbind(design,y),chrom))
  k <- ncol(design)
  output <- k+seq_len(ncol(y))
  n <- g[1,1,]
  averages <- sweep(g[1,output,],2,n,"/")
  product <- sweep(g[output,output,],3,n,"/")
  baseline <- vapply(1:20,function(i) tcrossprod(averages[,i]),matrix(0,ncol(y),ncol(y)))
  predicted <- sweep(fitted_products(g,seq_len(k),output),3,n,"/")
  result <- list(uncentered=product,centered=product-baseline,score=predicted-baseline,
                 after_score=product-predicted)
  if (detail) {
    exact <- sweep(word_products(y,chrom,word)$gram,3,n,"/")
    result$motif <- exact-baseline
    result$after_motif <- product-exact
  }
  list(moments=result,means=averages)
}

# First four columns are the two sex-specific pairs in the lab. The
# next two are the younger mice or cortical controls. Nanopore has just
# those two animals. Only the four-animal studies have a second group.
study_contrasts <- function(n) {
  stopifnot(n %in% c(6,8))
  sets <- n/2L
  mean <- matrix(0,sets,n)
  mean[1,c(1,3)] <- mean[2,c(2,4)] <- mean[3,5:6] <- .5
  if (sets==4L) mean[4,7:8] <- .5
  contrast <- rbind(c(1,0),c(0,1),c(-1,1))
  delta <- matrix(0,if (sets==4L) 6 else 4,sets)
  delta[1:3,1:2] <- contrast
  if (sets==4L) delta[4:6,3:4] <- contrast else delta[4,3] <- 1
  rownames(delta) <- head(partner_names,nrow(delta))
  list(pool=mean,contrast=delta)
}
# Observed uses products of averages. Crossed replaces each within-group
# square with a product from two different animals. Also cross the male
# and female pools for mutant versus control in EM. Between-study
# products already compare independent samples, so leave them alone.
project_studies <- function(g,crossed) {
  combine <- study_contrasts(dim(g)[1])
  mean <- combine$pool
  delta <- combine$contrast
  out <- array(NA_real_,c(6,6,20),dimnames=list(partner_names,partner_names,c("full",autosomes)))
  k <- seq_len(nrow(delta))
  for (i in 1:20) {
    z <- g[,,i]
    product <- mean%*%z%*%t(mean)
    if (crossed) {
      product[1,1] <- z[1,3]
      product[2,2] <- z[2,4]
      product[1,2] <- product[2,1] <- (z[1,4]+z[3,2])/2
      product[3,3] <- z[5,6]
      if (nrow(product)==4L) product[4,4] <- z[7,8]
    }
    out[k,k,i] <- delta%*%product%*%t(delta)
  }
  out
}
