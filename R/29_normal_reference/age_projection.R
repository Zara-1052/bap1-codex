# 29_normal_reference/age_projection.R
# Input columns are two P12, two P94, four adult control
# and four adult mutant H3K27me1 measurements, in that order.
source("29_normal_reference/age_measurements.R")
source("29_visibility/reference_models.R")
weighted_covariance <- function(x,w) {
  w <- w/sum(w)
  deviations <- sweep(x,2L,as.vector(crossprod(w,x)),"-")
  value <- crossprod(deviations,w*deviations)
  stopifnot(max(abs(value-t(value)))<1e-11)
  value
}

# A and B use one library from each normal age. D is P94 minus
# P12 and L is the mature level. Exchanging P94 indices changes
# the split sensitivities but preserves the all-library mean.
normal_pairs <- function(assignment) {
  index <- if (assignment=="ordered") c(3L,4L) else c(4L,3L)
  a <- b <- matrix(0,12L,2L,dimnames=list(NULL,c("D","L")))
  a[index[1L],] <- 1
  a[1L,"D"] <- -1
  b[index[2L],] <- 1
  b[2L,"D"] <- -1
  list(first=a,second=b,average=(a+b)/2)
}

# Return the two projection matrices and their support
# diagnostics. The cross-replicate denominator assumes
# independent errors. It need not be positive definite.
normal_projection <- function(covariance,assignment) {
  pairs <- normal_pairs(assignment)
  a <- pairs$first
  b <- pairs$second
  m <- pairs$average
  cross <- t(a)%*%covariance%*%b
  repeat_cor <- cross[1,1]/sqrt(drop(t(a[,1])%*%covariance%*%a[,1])*
                             drop(t(b[,1])%*%covariance%*%b[,1]))
  denominators <- list(observed=t(m)%*%covariance%*%m,cross=(cross+t(cross))/2)
  numerator <- t(m)%*%covariance[,5:12]
  slopes <- diagnostics <- list()
  for (method in names(denominators)) {
    den <- denominators[[method]]
    min_eigen <- min(eigen(den,symmetric=TRUE,only.values=TRUE)$values)
    rho <- if (all(diag(den)>0)) den[1,2]/sqrt(prod(diag(den))) else NA_real_
    condition <- if (is.finite(rho) && abs(rho)<1) (1+abs(rho))/(1-abs(rho)) else Inf
    age_valid <- den[1,1]>1e-10
    adjusted_valid <- min_eigen>1e-10 && condition<100
    diagnostics[[method]] <- data.table(method,var_D=den[1,1],var_L=den[2,2],cov_DL=den[1,2],
       cross_repeat=repeat_cor,age_endpoint_cor=rho,condition_scaled=condition,min_eigen,
       age_valid,adjusted_valid)
    if (age_valid) slopes[[method]]$age <- numerator[1L,]/den[1,1]
    if (adjusted_valid) {
      joint <- solve(den,numerator)
      slopes[[method]]$age_at_fixed_adult <- joint[1L,]
      slopes[[method]]$adult_at_fixed_age <- joint[2L,]
    }
  }
  list(slopes=slopes,diagnostics=rbindlist(diagnostics))
}
# Direct weighted regression as an independent check on the
# observed covariance projection. One column per adult sample.
direct_slopes <- function(normal,outcome,w) {
  D <- group_change(normal)
  L <- rowMeans(normal[,3:4])
  model <- cbind(intercept=1,D,L)
  no_adjustment <- lm.fit(model[,1:2]*sqrt(w),outcome*sqrt(w))
  adjusted <- lm.fit(model*sqrt(w),outcome*sqrt(w))
  list(age=no_adjustment$coefficients[2,],age_at_fixed_adult=adjusted$coefficients[2,],
       adult_at_fixed_age=adjusted$coefficients[3,])
}
genotype_shift <- function(coef) mean(coef[5:8]-coef[1:4])
age_terms <- c("age","age_at_fixed_adult","adult_at_fixed_age")
