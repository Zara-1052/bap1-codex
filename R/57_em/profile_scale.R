# 57_em/profile_scale.R
# Compare slopes, magnitudes and projections. These answer different
# questions even when all slopes are positive. Input arrays contain
# chromosome sums of predictor and response products from 57l.
source("57_em/strand_moments.R")
profile_summary <- function(g) {
  m <- cross_sex(g[8:11,8:11,,drop=FALSE],g[1,1,])
  fit <- moment_fit(g,1:7,8:11)
  a <- (fit["A",1,]+fit["A",3,])/2
  b <- (fit["A",2,]+fit["A",4,])/2
  stopifnot(min(m[,c("C","M")])>0)
  cbind(C=m[,"C"],M=m[,"M"],cross=m[,"shared"],observed_change2=m[,"delta"],
        control_A=a,mutant_A=b)
}

# Fit a scale on the general sample. Each column is a held-out target
# chromosome and each row a genomic omission. The diagonal excludes the
# same chromosome only once and gets zero weight in the evaluation.
train_scale <- function(background) {
  keep <- rbind(rep(1,19),1-diag(19))
  dimnames(keep) <- list(c("full",autosomes),autosomes)
  profile <- slope <- keep
  totals <- omit_products(background)
  for (k in 1:19) {
    train <- totals
    train[,,-(1+k)] <- train[,,-(1+k)]-array(background[,,k],c(11,11,19))
    m <- profile_summary(train)
    stopifnot(min(m[,"control_A"])>.1)
    profile[,k] <- m[,"cross"]/m[,"C"]
    slope[,k] <- m[,"mutant_A"]/m[,"control_A"]
  }
  list(profile=profile,A=slope,keep=keep)
}

# The test profile in one chromosome inherits the slope fitted without
# that chromosome. Compute its residual product and its predicted
# coefficient conditional on all six sequence contrasts.
apply_scale <- function(z,trained) {
  q <- omit_products(z)
  n <- q[1,1,]
  all <- profile_summary(q)
  C <- all[,"C"]
  M <- all[,"M"]
  both <- all[,"cross"]
  shift <- all[,"observed_change2"]
  wt <- all[,"control_A"]
  mut <- all[,"mutant_A"]
  alpha <- both/C
  result <- cbind(all,profile_projection=alpha,profile_magnitude_ratio=sqrt(M/C),
      change_A=mut-wt,projected_A=alpha*wt,residual_A=mut-alpha*wt,
      within_residual2=M-both^2/C)
  if (min(wt)>.04) result <- cbind(result,A_ratio=mut/wt)
  if (min(shift)>0) result <- cbind(result,within_fraction=1-result[,"within_residual2"]/shift)
  per_chr <- cross_sex(z[8:11,8:11,],rep(1,19))
  # XY combines one control of each sex and all seven design columns.
  xy <- (z[1:7,8,]+z[1:7,10,])/2
  for (name in c("profile","A")) {
    coeff <- trained[[name]]
    scaled <- coeff*trained$keep
    error <- per_chr[,"M"]*t(trained$keep)-2*per_chr[,"shared"]*t(scaled)+per_chr[,"C"]*t(scaled^2)
    residual <- colSums(error)/n
    prediction <- vapply(1:20,function(i) solve(q[1:7,1:7,i],xy%*%scaled[i,])[2,1],0.0)
    field <- cbind(residual2=residual,prediction_A=prediction,remainder_A=mut-prediction,
                   scale=as.vector(scaled%*%z[1,1,])/n)
    if (min(shift)>0) field <- cbind(field,fraction=1-residual/shift)
    colnames(field) <- paste0("other_",name,"_",colnames(field))
    result <- cbind(result,field)
  }
  result
}

# Compute the ratio of averaged quantities separately. Conditioning
# on positive change moments makes some fractions unavailable.
ratio_after_pooling <- function(m) {
  C <- m[,"C"]
  M <- m[,"M"]
  shared <- m[,"cross"]
  change <- m[,"observed_change2"]
  out <- cbind(A_ratio=m[,"mutant_A"]/m[,"control_A"],
      profile_magnitude_ratio=sqrt(M/C),profile_projection=shared/C)
  if (min(change)>0) out <- cbind(out,within_fraction=1-(M-shared^2/C)/change,
                other_profile_fraction=1-m[,"other_profile_residual2"]/change)
  out
}
