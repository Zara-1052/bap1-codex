# 51_dyads/moments.R
# For each pair of percentage columns sum weighted products of the
# observations. A row can be a site or an entire region.
products <- function(x,weight=NULL) {
  if (is.null(weight)) return(crossprod(x))
  stopifnot(length(weight)==nrow(x),all(weight>=0))
  crossprod(x*weight,x)
}

# The input contains one row per site occurrence, contiguous within
# region. Retain empty regions in the audit but omit them from means.
locus_moments <- function(values,sites) {
  n <- sites$n[sites$n>0]
  region <- sites$region
  stopifnot(sum(n)==nrow(values),length(n)>0)
  mu <- rowsum(values,region,reorder=FALSE)/n
  weight <- rep(1/n,n)
  a <- products(values,weight)
  b <- products(mu)
  all <- list(site=a,locus=b,mean=colSums(mu))
  multi <- n>=2
  if (!any(multi)) return(list(all=all))
  # A single CpG contributes the same product to site and locus.
  if (!all(multi)) {
    singles <- products(mu[!multi,,drop=FALSE])
    a <- a-singles
    b <- b-singles
  }
  # Ordered pairs without replacement have n(n-1) possible indices.
  # Remove each diagonal product before dividing by this denominator.
  inverse <- numeric(length(n))
  inverse[multi] <- 1/(n[multi]-1)
  other <- products(mu,inverse*n)-products(values,weight*rep(inverse,n))
  if (nrow(values)<4000 && max(n)<40) {
    # Independent enumeration on small panels.
    direct <- matrix(0,32,32)
    for (k in which(sites$n>=2)) {
      z <- values[region==k,,drop=FALSE]
      m <- nrow(z)
      direct <- direct+crossprod(z,(1-diag(m)) %*% z)/(m*(m-1))
    }
    stopifnot(all(abs(other-direct)<=1e-6+1e-8*abs(direct)))
  }
  list(all=all,multi=list(site=a,locus=b,other=other,mean=colSums(mu[multi,,drop=FALSE])))
}

# Here every observed dyad carries one vote. Replacing it by its
# bin mean keeps the parent weight. Bins start at chromosome zero
# and only occupied bins enter the product.
nested_moments <- function(pos,values,widths) {
  stopifnot(all(diff(pos)>0))
  bins <- list()
  sizes <- integer()
  total <- colSums(values)
  for (width in widths) {
    bin <- pos%/%width
    n <- rle(bin)$lengths
    sums <- rowsum(values,bin,reorder=FALSE)
    stopifnot(all(abs(colSums(sums)-total)<=1e-8*(1+abs(total))))
    tag <- as.character(width)
    bins[[tag]] <- products(sums,1/n)
    sizes[tag] <- length(n)
  }
  bins$site <- products(values)
  bins$mean <- total
  list(data=bins,n_sub=c(sizes,site=length(pos),mean=1L))
}
