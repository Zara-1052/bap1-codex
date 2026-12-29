# 62_mixture_critique/unknown_profiles.R
# Linear programs bound effective DNA fractions. The paired genotype
# profiles have a common offset and share most constraints across panels.
optimizer <- reticulate::import("scipy.optimize",convert=FALSE)
minimum_fraction <- function(objective,upper,rhs,bounds,equality=NULL,total=NULL) {
  result <- optimizer$linprog(as.numeric(objective),A_ub=unname(upper),b_ub=unname(rhs),
    A_eq=equality,b_eq=total,bounds=unname(bounds),method="highs",options=list(threads=1L))
  if (reticulate::py_to_r(result$status)==2L) return(NULL)
  if (!reticulate::py_to_r(result$success)) stop(reticulate::py_to_r(result$message))
  x <- array_from_file(result$x)
  stopifnot(max(upper%*%x-rhs,bounds[,1]-x,x-bounds[,2])<=1e-7)
  if (!is.null(equality)) stopifnot(max(abs(equality%*%x-total))<=1e-8)
  list(x=x,minimum=reticulate::py_to_r(result$fun))
}

# Given profiles A, B and the two genotype changes, minimize the
# larger of the two unknown fractions. Each unknown contribution is a
# fraction times a percentage, and is allowed to vary by arm.
missing_material <- function(profile,delta,control,floor,offset,limit,error,side) {
  k <- nrow(profile)
  n <- 3L*k+8L
  basis <- diag(n)
  ctrl <- basis[seq_len(k),]
  mut <- basis[k+seq_len(k),]
  difference <- basis[2L*k+seq_len(k),]
  new_c <- basis[3L*k+1L,]
  new_m <- basis[3L*k+2L,]
  rates_c <- basis[3L*k+3:4,]
  rates_m <- basis[3L*k+5:6,]
  bias <- basis[n-1L,]
  maximum <- basis[n,]
  equality <- rbind(colSums(ctrl)+new_c,colSums(mut)+new_m)
  # Unknown populations in the two genotypes are counted as disjoint
  # in the total variation constraint. Each measured class has a
  # separate auxiliary upper bound on its absolute weight change.
  A <- rbind(new_c-maximum,new_m-maximum)
  rhs <- c(0,0)
  for (i in seq_len(k)) {
    A <- rbind(A,ctrl[i,]-mut[i,]-difference[i,],mut[i,]-ctrl[i,]-difference[i,])
    rhs <- c(rhs,0,0)
  }
  A <- rbind(A,colSums(difference)+new_c+new_m,-ctrl[1,],-mut[1,])
  rhs <- c(rhs,2*limit,-floor,-floor)
  if (side %in% c("ctrl","mut")) {
    A <- rbind(A,if (side=="ctrl") new_m else new_c)
    rhs <- c(rhs,0)
  }
  # In the bounded case an unknown rate may lie anywhere from P12
  # to adult control. Its profile need not resemble one known age.
  if (side=="bounded") for (group in c("ctrl","mut")) {
    amount <- if (group=="ctrl") new_c else new_m
    rates <- if (group=="ctrl") rates_c else rates_m
    for (j in 1:2) {
      A <- rbind(A,control[1,j]*amount-rates[j,],rates[j,]-control[2,j]*amount)
      rhs <- c(rhs,0,0)
    }
  }
  for (j in 1:2) {
    response <- as.numeric(profile[,j]%*%(mut-ctrl))+rates_m[j,]-rates_c[j,]+bias
    A <- rbind(A,rates_c[j,]-100*new_c,rates_m[j,]-100*new_m,response,-response)
    rhs <- c(rhs,0,0,delta[j]+error,-delta[j]+error)
  }
  bounds <- matrix(c(rep(0,n),rep(Inf,n)),ncol=2L)
  bounds[n-1L,] <- c(-offset,offset)
  fit <- minimum_fraction(maximum,A,rhs,bounds,equality,c(1,1))
  if (is.null(fit)) return(data.frame(success=FALSE))

  # Check the resulting compositions directly, including both restored
  # percentage-point changes. Preserve one optimally permissive example.
  x <- fit$x
  u <- x[3*k+1L]
  w <- x[3*k+2L]
  a <- x[seq_len(k)]
  b <- x[k+seq_len(k)]
  tv <- (sum(abs(b-a))+u+w)/2
  raw <- matrix(x[3*k+3:6],nrow=2,byrow=TRUE)
  restored <- as.numeric((b-a)%*%profile)+raw[2,]-raw[1,]+x[n-1L]
  stopifnot(max(abs(delta-restored))<=error+1e-7,tv<=limit+1e-8,fit$minimum<=1+1e-8)
  if (side!="bounded" && offset==100 && limit==1) {
    d <- profile[,1]-profile[,2]
    denominator <- switch(side,either=200-diff(range(d)),ctrl=100-max(d),mut=100+min(d))
    numerator <- delta[2]-delta[1]-2*error-(1-floor)*diff(range(d))
    stopifnot(abs(fit$minimum-max(0,numerator/denominator))<1e-8)
  }
  result <- data.frame(success=TRUE,maximum_missing=fit$minimum,missing_c=u,missing_m=w,
    tv=tv,offset_in_solution=x[n-1L],fitted_A=restored[1],fitted_B=restored[2],row.names=NULL)
  labels <- rownames(profile)
  result[paste0("ctrl_",labels)] <- as.list(a)
  if (u>1e-8) result[c("ctrl_other_A","ctrl_other_B")] <- as.list(raw[1,]/u)
  result[paste0("mut_",labels)] <- as.list(b)
  if (w>1e-8) result[c("mut_other_A","mut_other_B")] <- as.list(raw[2,]/w)
  result
}

# When relative recovery in A and B differs by at most R, the extreme
# lies at a single class or a combination of two classes. For each ordered
# pair consider its interior stationary point. Keep the original tie order.
highest_difference <- function(m,R) {
  stopifnot(R>=1,all(is.finite(m)))
  pure <- m[,1]-m[,2]
  i <- unname(tail(which(pure==max(pure)),1L))
  best <- c(value=unname(pure[i]),i=i,j=i,p=1,q=1)
  if (R==1) return(best)
  pairs <- which(outer(m[,1],m[,1],">") & outer(m[,2],m[,2],">"),arr.ind=TRUE)
  if (!nrow(pairs)) return(best)
  a <- m[pairs[,1],1]-m[pairs[,2],1]
  b <- m[pairs[,1],2]-m[pairs[,2],2]
  q <- (sqrt(R*a/b)-1)/(R-1)
  p <- R*q/(1+(R-1)*q)
  values <- pure[pairs[,2]]+a*p-b*q
  use <- which(q>0 & q<1 & values>=best["value"])
  if (length(use)) {
    candidates <- rbind(best,cbind(value=values[use],i=pairs[use,1],j=pairs[use,2],p=p[use],q=q[use]))
    selected <- order(-candidates[,"value"],-candidates[,"i"],-candidates[,"j"])[1]
    best <- candidates[selected,]
  }
  best
}
allowed_span <- function(m,R) unname(highest_difference(m,R)[1]+highest_difference(-m,R)[1])
required_odds <- function(m,target) {
  common <- diff(range(m[,1]-m[,2]))
  independent <- diff(range(m[,1]))+diff(range(m[,2]))
  stopifnot(abs(allowed_span(m,1)-common)<1e-9)
  if (target<=common) return(1)
  if (target>=independent) return(Inf)
  answer <- uniroot(function(r) allowed_span(m,r)-target,c(1,1e5),tol=1e-12)$root
  stopifnot(abs(allowed_span(m,answer)-target)<1e-7)
  answer
}
