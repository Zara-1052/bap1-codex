# 48_inside_genes/four_profiles.R
# Compare arm means of 16 DNA libraries with a single chromosome
# omitted everywhere it contributes. M and H are typed 5mCG and 5hmCG.
source("48_inside_genes/four_contrasts.R")
forms <- c("T","M","H","untyped","share_group","share_region")
age_terms <- c("P12","adult","interaction","normal","mut_age","P12_ctrl","adult_ctrl","P12_mut","adult_mut")
genomes <- c("all",paste0("chr",1:19))

# A locus must have typed modification in every pool of every included
# region to contribute its individual share. Keep it in the ratio of means.
typed_support <- function(dna) {
  Reduce("&",lapply(dna,function(x) rowSums(x$M+x$H<=0)==0L))
}
from_dna_table <- function(x) {
  setNames(lapply(four_labels,function(f) as.matrix(x[paste0(f,0:15)])),four_labels)
}
# For every omission, return one normalized column per arm. No retained
# observation is assigned a different histone class after the omission.
genomic_weights <- function(w,chrom) {
  use <- outer(chrom,genomes,"!=")
  out <- do.call(cbind,lapply(seq_len(ncol(w)),function(j) w[,j]*use))
  if (any(colSums(out)<=0)) stop("No positive support in column ",which(colSums(out)<=0)[1])
  sweep(out,2,colSums(out),"/")
}

# Return omission by arm by pool by form. With two sets of weights,
# train on suffix or batch 1 and evaluate 2, then reverse the assignment.
# The older calculation used the same weights for all 16 pools.
arm_profiles <- function(dna,w,chrom,typed) {
  separated <- length(w)==2L
  out <- array(NA_real_,c(20,4,16,length(forms)),dimnames=list(genomes,four_arms,NULL,forms))
  for (i in seq_along(w)) {
    j <- if (separated) seq(3L-i,16L,2L) else 1:16
    every <- genomic_weights(w[[i]],chrom)
    defined <- genomic_weights(w[[i]][typed,,drop=FALSE],chrom[typed])
    measure <- function(values,weight=every) array(crossprod(weight,values),c(20,4,length(j)))
    total <- measure(dna$T[,j])
    m <- measure(dna$M[,j])
    h <- measure(dna$H[,j])
    untyped <- if (separated) total-m-h else measure(dna$T[,j]-dna$M[,j]-dna$H[,j])
    ratio <- 100*dna$H[typed,j,drop=FALSE]/(dna$M[typed,j,drop=FALSE]+dna$H[typed,j,drop=FALSE])
    out[,,j,"T"] <- total
    out[,,j,"M"] <- m
    out[,,j,"H"] <- h
    out[,,j,"untyped"] <- untyped
    out[,,j,"share_group"] <- 100*h/(m+h)
    out[,,j,"share_region"] <- measure(ratio,defined)
  }
  stopifnot(all(is.finite(out)))
  out
}
# Every column of the reshaped array is one omission, pool and form.
# The contrast is a signed sum over the four arm means.
arm_difference <- function(profile,tests=four_tests) {
  matrix <- matrix(aperm(profile,c(2,1,3,4)),nrow=4L)
  y <- array(tests%*%matrix,c(nrow(tests),20L,16L,length(forms)),
             dimnames=list(rownames(tests),genomes,NULL,forms))
  aperm(y,c(2,1,3,4))
}

# P12 suffix and adult batch refer to different cohorts. The variance
# of a change of contrasts sums the age-specific variances, using Welch df.
pool_half <- function(x,y=NULL) {
  variance <- function(z) rowSums((z-rowMeans(z))^2)/12
  a <- variance(x)
  if (is.null(y)) return(qt(.975,3)*sqrt(a))
  b <- variance(y)
  df <- 3*(a+b)^2/(a^2+b^2)
  qt(.975,df)*sqrt(a+b)
}
as_pool_matrix <- function(x) {
  # Rows are all contrast/form combinations. Within every row the
  # four values are F1, F2, M1 and M2.
  y <- matrix(aperm(x[1,,, ],c(1,3,2)),ncol=4)
  colnames(y) <- c("f1","f2","m1","m2")
  y
}
age_effects <- function(x,stages=age_terms,include_drop=FALSE) {
  values <- list(P12_ctrl=x[,,1:4, ],P12_mut=x[,,5:8, ],adult_ctrl=x[,,9:12, ],adult_mut=x[,,13:16, ])
  values$P12 <- values$P12_mut-values$P12_ctrl
  values$adult <- values$adult_mut-values$adult_ctrl
  values$interaction <- values$adult-values$P12
  values$normal <- values$adult_ctrl-values$P12_ctrl
  values$mut_age <- values$adult_mut-values$P12_mut
  compare <- list(interaction=c("P12","adult"),normal=c("P12_ctrl","adult_ctrl"),mut_age=c("P12_mut","adult_mut"))
  label <- expand.grid(contrast=dimnames(x)[[2]],form=forms,stringsAsFactors=FALSE)
  rows <- list()
  for (stage in stages) {
    z <- values[[stage]]
    mean <- matrix((z[,,1, ]+z[,,2, ]+z[,,3, ]+z[,,4, ])/4,nrow=20L)
    omit <- mean[-1,,drop=FALSE]
    genomic <- qt(.975,18)*sqrt(18/19*colSums(sweep(omit,2,colMeans(omit))^2))
    point <- mean[1, ]
    pairs <- as_pool_matrix(z)
    if (stage %in% names(compare)) {
      choose <- compare[[stage]]
      width <- pool_half(as_pool_matrix(values[[choose[1]]]),as_pool_matrix(values[[choose[2]]]))
    } else width <- pool_half(pairs)
    stopifnot(all(is.finite(width)),all(is.finite(genomic)))
    part <- data.frame(label,stage,value=point,chr_lo=point-genomic,chr_hi=point+genomic,
                       pool_lo=point-width,pool_hi=point+width)
    if (include_drop) {
      part$min_drop <- apply(omit,2,min)
      part$max_drop <- apply(omit,2,max)
    }
    if (stage %in% c("P12","adult") || (include_drop && stage!="interaction"))
      part <- data.frame(part,pairs,b1=rowMeans(pairs[,c(1,3)]),b2=rowMeans(pairs[,c(2,4)]))
    rows[[stage]] <- part
  }
  dplyr::bind_rows(rows)
}
pool_table <- function(profile,pools) {
  meta <- expand.grid(arm=four_arms,sample_id=pools$sample_id,stringsAsFactors=FALSE)
  data.frame(meta,offset=rep(0:15,each=4L),setNames(as.data.frame(matrix(profile[1,,, ],nrow=64L)),forms))
}
