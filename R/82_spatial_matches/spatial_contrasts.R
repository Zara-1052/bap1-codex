# 82_spatial_matches/spatial_contrasts.R
# Differences are specified by named coefficients. The interaction
# asks whether the joint response differs from the sum of the two
# responses after subtracting the change observed in neither.
source("82_spatial_matches/matched_weights.R")
arm_contrasts <- list(U_vs_neither=c(U=1,neither=-1),A_vs_neither=c(A=1,neither=-1),
   both_vs_A=c(both=1,A=-1),both_vs_U=c(both=1,U=-1),A_vs_U=c(A=1,U=-1),
   both_vs_neither=c(both=1,neither=-1),interaction=c(both=1,U=-1,A=-1,neither=1),
   KR_vs_Ac=c(KR=1,Ac=-1),gain_vs_below=c(R_gain=1,R_below=-1))
band_contrasts <- list(core_minus_outer=c(core=1,outer=-1),mid_minus_outer=c(mid=1,outer=-1),
                       core_minus_mid=c(core=1,mid=-1))
# A single-age estimate uses its four observed pair values. An age
# contrast instead combines the two independent age variances with
# Welch degrees of freedom. Combined CH tracks cannot give a pool SE.
spatial_intervals <- function(y) {
  # y is omission by pool by assay. Append the four age comparisons.
  names_y <- dimnames(y)[[3]]
  chemistry <- c("T","M","H","share")
  age <- paste0("age_",chemistry)
  primary <- grep("^(adult|P12)_",names_y)
  adult <- match(paste0("adult_",chemistry),names_y)
  p12 <- match(paste0("P12_",chemistry),names_y)
  stopifnot(!anyNA(c(adult,p12)),dim(y)[1]==20L,dim(y)[2]==4L)
  estimates <- matrix(NA_real_,20L,length(names_y)+4L,
                 dimnames=list(c("full",autosomes),c(names_y,age)))
  estimates[,names_y] <- apply(y,c(1,3),mean)
  estimates[,age] <- apply(y[, ,adult,drop=FALSE]-y[, ,p12,drop=FALSE],c(1,3),mean)
  point <- estimates[1, ]
  omitted <- estimates[-1, ]
  # Keep the two printed 95% t multipliers used in the archive.
  half <- 2.10092204024*sqrt(18/19*colSums(sweep(omitted,2,colMeans(omitted))^2))
  variance <- apply(y[1, , ],2,var)/4
  pools <- matrix(NA_real_,length(point),4L,dimnames=list(names(point),measured_pairs))
  pools[primary, ] <- t(y[1, ,primary])
  width <- rep(NA_real_,length(point))
  names(width) <- names(point)
  width[primary] <- 3.182446305*sqrt(variance[primary])
  total <- variance[adult]+variance[p12]
  df <- ifelse(total>0,3*total^2/(variance[adult]^2+variance[p12]^2),3)
  width[age] <- sqrt(total)*qt(.975,df)
  data.frame(outcome=names(point),effect=point,genome_lo=point-half,genome_hi=point+half,
             pool_lo=point-width,pool_hi=point+width,pools,row.names=NULL)
}
# Group and band contrasts always use the same omission and DNA pool
# before either average or interval is calculated.
eligible_contrasts <- function(levels,contrasts) {
  single <- setNames(lapply(levels,function(k) setNames(1,k)),levels)
  available <- vapply(contrasts,function(x) all(names(x) %in% levels),TRUE)
  c(single,contrasts[available])
}
compare_spatial <- function(x) {
  groups <- unique(x$group)
  bands <- unique(x$zone)
  terms <- unique(x$metric)
  # Explicit indexing avoids dependence on group or band sort order.
  array <- array(NA_real_,c(length(groups),length(bands),20L,4L,length(terms)),
      dimnames=list(groups,bands,c("full",autosomes),measured_pairs,terms))
  indices <- cbind(match(x$group,groups),match(x$zone,bands),x$omit+1L,1L,match(x$metric,terms))
  for (i in 1:4) {
    indices[,4] <- i
    array[indices] <- x[[measured_pairs[i]]]
  }
  stopifnot(!anyNA(array),nrow(x)*4==length(array))
  comparisons <- eligible_contrasts(groups,arm_contrasts)
  zones <- eligible_contrasts(bands,band_contrasts)
  results <- list()
  for (label in names(comparisons)) for (zone in names(zones)) {
    c <- comparisons[[label]]
    d <- zones[[zone]]
    total <- 0
    for (arm in names(c)) for (location in names(d))
      total <- total+c[arm]*d[location]*array[arm,location, , , ]
    results[[paste(label,zone)]] <- data.frame(x[1,model_keys],comparison=label,zone,
                           spatial_intervals(total),row.names=NULL)
  }
  dplyr::bind_rows(results)
}
compare_all <- function(profiles) {
  key <- do.call(paste,profiles[model_keys])
  blocks <- split(profiles,factor(key,levels=sort(unique(key),method="radix")))
  dplyr::bind_rows(lapply(blocks,compare_spatial))
}
