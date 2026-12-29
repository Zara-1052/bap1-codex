# 68_amount/amount_components.R
# Decompose H and accumulate the linear models within one chromosome.
# Every entry in the output can be added across chromosomes or removed
# to calculate a chromosome omission. Input DNA measurements are fractions.
source("68_amount/strand_levels.R")

# A difference of the two strands already eliminates a dyad intercept.
# For distinct CpGs, remove the mean score of their 500 bp window.
# The default splits one vote equally among its retained dyads.
local_design <- function(x,region,kind,equal_sites=FALSE) {
  n <- rle(region)$lengths
  stopifnot(!is.unsorted(region),length(region)==nrow(x),min(n)>=2L)
  id <- rep(seq_along(n),n)
  weight <- if (equal_sites) rep(1,nrow(x)) else 1/n[id]
  centered <- if (kind=="dyad") x-(rowsum(x,id,reorder=FALSE)/n)[id,,drop=FALSE] else x
  wx <- centered*weight
  xx <- crossprod(wx,x)
  stopifnot(max(abs(xx-t(xx)))<1e-7)
  if (kind=="dyad") stopifnot(max(abs(colSums(wx)))<1e-7)
  list(x=x,id=id,n=n,weight=weight,wx=wx,xx=xx,kind=kind)
}

# First give every CpG its own share of the tile's modified DNA.
# Its expected H at a *common* H/T share is proportional to its T.
# The remainder measures a change of composition at fixed local share.
dyad_parts <- function(design,y) {
  t <- y[,"T"]
  h <- y[,"H"]
  id <- design$id
  total <- as.vector(rowsum(t,id,reorder=FALSE))
  ox <- as.vector(rowsum(h,id,reorder=FALSE))
  amount <- t*ratio_or_zero(ox,total)[id]
  stopifnot(max(abs(rowsum(h-amount,id,reorder=FALSE)))<1e-10)
  # For the share slope remove each T-weighted window mean anew.
  # The arbitrary center in an all-zero window vanishes with its weight.
  center <- rowsum(design$x*t,id,reorder=FALSE)/replace(total,total==0,1)
  weighted <- (design$x-center[id,,drop=FALSE])*(design$weight*t)
  list(y=y,amount=amount,mass=t,direct=ratio_or_zero(h,t),weighted=weighted)
}
# Across strands the common share uses both T values at this CpG.
# When either strand lacks modified calls, composition and its weight
# are both zero. No assumption about joint states on a molecule enters.
strand_parts <- function(design,plus,minus) {
  a <- plus[,"T"]
  b <- minus[,"T"]
  y <- plus-minus
  amount <- y[,"T"]*ratio_or_zero(plus[,"H"]+minus[,"H"],a+b)
  mass <- ratio_or_zero(2*a*b,a+b)
  direct <- ratio_or_zero(plus[,"H"],a)-ratio_or_zero(minus[,"H"],b)
  stopifnot(max(abs(y[,"H"]-amount-mass*direct))<1e-12)
  list(y=y,amount=amount,mass=mass,direct=direct,weighted=design$wx*mass)
}
# Keep ordinary and modified-mass-weighted cross-products separate.
# The share column with equal site weights is estimable only when
# both mice have positive modified counts on both strands throughout.
amount_terms <- function(design,parts,share=FALSE) {
  y <- parts$y
  if (share) stopifnot(min(parts$mass)>0)
  stopifnot(max(abs(y[,"T"]-y[,"M"]-y[,"H"]-y[,"untyped"]))<1e-12)
  response <- cbind(y,amount=parts$amount,composition=y[,"H"]-parts$amount,
                      share=if (share) parts$direct else 0)
  stopifnot(all(is.finite(response)))
  xy <- crossprod(design$wx,response)
  weighted_xx <- crossprod(parts$weighted,design$x)
  stopifnot(max(abs(weighted_xx-t(weighted_xx)))<1e-7,
            max(abs(xy[,"composition"]-crossprod(parts$weighted,parts$direct)))<1e-8,
            max(abs(xy[,"amount"]+xy[,"composition"]-xy[,"H"]))<1e-8)
  w <- design$weight
  list(cov=design$xx,cross=xy,tcov=weighted_xx,xsum=colSums(design$wx),
       ysum=as.vector(crossprod(w,response)),
       total=c(sum(w),sum(w*parts$mass),sum(w*parts$mass*parts$direct)))
}
