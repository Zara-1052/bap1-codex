# 51_dyads/within.R
# Make compact keys for region x stratum without dropping repeated
# positions. The chromosome and summit center identify the locus.
compact_key <- function(left,right=NULL) {
  code <- as.double(left)
  if (!is.null(right)) code <- code*(1+max(right))+right
  stopifnot(min(code)>=0,max(code)<2^53,all(code==floor(code)))
  match(code,sort(unique(code),method="radix"))
}

# Normalize within each eligible element after giving a shared cell
# mass proportional to n0*n1/(n0+n1). With no support in both arms the
# cell contributes zero. Arm 2 identifies positions outside this test.
within_weights <- function(locus,cell,arm) {
  size <- max(cell)
  n0 <- tabulate(cell[arm==0],size)
  n1 <- tabulate(cell[arm==1],size)
  ok <- n0>0 & n1>0
  mass <- numeric(size)
  mass[ok] <- as.double(n0[ok])*n1[ok]/(n0[ok]+n1[ok])
  use <- ok[cell] & arm!=2
  w <- mass[cell[use]]/ifelse(arm[use]==0,n0[cell[use]],n1[cell[use]])
  total <- index_sum(w,locus[use],max(locus))/2
  weight <- numeric(length(locus))
  weight[use] <- w/total[locus[use]]
  for (key in list(cell,locus)) {
    a <- index_sum(weight*(arm==0),key,max(key))
    b <- index_sum(weight*(arm==1),key,max(key))
    stopifnot(max(abs(a-b))<1e-7)
  }
  stopifnot(all(abs(a[a>0]-1)<1e-7))
  list(weight=weight,used=a>0)
}

# Within a single window, compare high and low hydroxymethylated
# share while holding the control sum in a narrow bin. Keep all tied
# extrema, discard an intermediate position, and require separation.
share_extremes <- function(locus,x,width,limit) {
  total <- x[,"train_S"]
  h <- x[,"train_H"]
  bin <- round(total*20)%/%(20*width)
  cell <- compact_key(locus,bin)
  valid <- total>=10 & total<90
  f <- rep(NA_real_,length(total))
  f[valid] <- h[valid]/total[valid]
  eligible <- which(valid)
  ordering <- eligible[order(cell[eligible],f[eligible],method="radix")]
  first <- ordering[!duplicated(cell[ordering])]
  last <- ordering[!duplicated(cell[ordering],fromLast=TRUE)]
  low <- high <- rep(NA_real_,max(cell))
  low[cell[first]] <- f[first]
  high[cell[last]] <- f[last]
  separated <- valid & (high-low)[cell]>=limit-1e-8
  arm <- rep(2L,length(f))
  arm[separated & abs(f-low[cell])<=1e-8] <- 1L
  arm[separated & abs(f-high[cell])<=1e-8] <- 0L
  list(cell=cell,arm=arm)
}

# Preserve the identity and number of elements before comparing a
# matched subset with all measured sites in those same elements.
within_contrast <- function(panel,rule,test,pair,zone,locus,cell,arm,x,chr) {
  fit <- within_weights(locus,cell,arm)
  n <- sum(fit$used)
  key <- data.frame(panel,rule,test,pair,n,available=length(fit$used),
              n0=sum(fit$weight[arm==0]>0),n1=sum(fit$weight[arm==1]>0))
  if (n<20) return(list(support=key,outcomes=NULL))
  terms <- weighted_arms(x,chr,arm,fit$weight,n)
  out <- data.frame(key,mode="matched",terms)
  if (test=="spatial") {
    base <- numeric(length(locus))
    for (z in 0:1) {
      use <- fit$used[locus] & zone==z
      base[use] <- 1/tabulate(locus[use])[locus[use]]
    }
    baseline <- weighted_arms(x,chr,zone,base,n)
    out <- rbind(out,data.frame(key,mode="all_same_elements",baseline))
  }
  list(support=key,outcomes=out)
}
