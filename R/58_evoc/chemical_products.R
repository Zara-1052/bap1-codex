# 58_evoc/chemical_products.R
source("58_evoc/product_shares.R")

# Return a weight per dyad, and a two-column numerator per quantity.
# The same pair of pools contributes at both physical strands.
chemical_products <- function(y,depth,mode,em=NULL) {
  t <- y[,,,"T"]
  stopifnot(min(depth)>=2,all(is.finite(y)))
  # Observed T times itself includes a read paired with itself.
  # For b modified among n, use b(b−1)/(n(n−1)). For H nested
  # in T the corresponding numerator is h(b−1).
  extra <- switch(mode,raw=t,independent_reads=(depth*t-1)/(depth-1),EM=em)
  stopifnot(!is.null(extra),identical(dim(extra),dim(t)))
  if (mode=="EM") stopifnot(all(extra>=0 & extra<=1))
  square <- t*extra
  opposite <- (t[,1,]*t[,2,])[,2:1]
  weight <- t[,1,1]*t[,1,2]*t[,2,1]*t[,2,2]
  difference <- function(a,b) a[,2,]*b[,1,]-a[,1,]*b[,2,]
  total <- opposite*difference(square,t)
  result <- list(T=total)
  for (name in c("M","H","untyped")) {
    fraction <- y[,,,name]
    product <- fraction*extra
    measured <- opposite*difference(product,t)
    balance <- opposite*difference(fraction,square)
    result[[name]] <- measured
    result[[paste0(name,"_share")]] <- opposite*difference(fraction,t)
    result[[paste0(name,"_from_T")]] <- (measured-balance)/2
    result[[paste0(name,"_from_share")]] <- (measured+balance)/2
    stopifnot(max(abs(result[[paste0(name,"_from_T")]]+
                         result[[paste0(name,"_from_share")]]-measured))<1e-11)
  }
  sum_components <- function(suffix) Reduce("+",result[paste0(c("M","H","untyped"),suffix)])
  stopifnot(max(abs(sum_components("")-total))<1e-11,max(abs(sum_components("_from_share")))<1e-11,
            max(abs(sum_components("_from_T")-total))<1e-11)
  if (mode=="EM") stopifnot(max(abs((em[,2,]-em[,1,])*weight-total))<1e-11)
  list(weight=weight,terms=result)
}

# Compute the same contrast on the two oriented sides and their
# difference and mean, always using the full dyad as sampling unit.
summarize_products <- function(chrom,products) {
  den <- omit_sums(chrom,products$weight)[,1]
  q <- array(0,c(20,length(products$terms),4),dimnames=list(NULL,names(products$terms),sides))
  for (name in names(products$terms)) {
    rates <- 100*omit_sums(chrom,products$terms[[name]])/den
    q[,name,] <- four_sides(rates[,1],rates[,2])
  }
  q
}
