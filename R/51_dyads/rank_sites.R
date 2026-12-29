# 51_dyads/rank_sites.R
# For ordered groups of sites, return high-quarter minus low-quarter
# weights in the original site order. Each side has mass one even if
# the requested count is fractional. A tie splits its mass equally.
quarter_weights <- function(region,score,n) {
  stopifnot(min(n)>=4L,length(n)==max(region),sum(n)==length(score))
  index <- order(region,score,method="radix")
  y <- score[index]
  g <- region[index]
  first <- c(1L,which(diff(g)!=0 | diff(y)!=0)+1L)
  size <- diff(c(first,length(g)+1L))
  preceding <- cumsum(n)-n
  offset <- first-1L-preceding[g[first]]
  width <- n[g[first]]
  take <- width/4
  low <- pmin(size,pmax(0,take-offset))/take
  high <- pmin(size,pmax(0,take+offset+size-width))/take
  sums <- rowsum(cbind(low,high),g[first],reorder=FALSE)
  stopifnot(max(abs(sums-1))<1e-10)
  weights <- numeric(length(g))
  weights[index] <- rep((high-low)/size,size)
  weights
}

# Each region needs four dyads to support two quarters. Rank a
# genotype change in one batch and measure both marks in the other.
rank_contrasts <- function(chr,panel,window,regions,sites,delta) {
  keep <- sites$n>=4
  if (!any(keep)) return(NULL)
  eligible <- keep[sites$region]
  r <- cumsum(keep)[sites$region[eligible]]
  index <- sites$index[eligible]
  n <- sites$n[keep]
  id <- if ("ncg" %in% names(regions)) {
    if (panel=="grid") regions$start[keep] else regions$id[keep]
  } else regions$center[keep]
  x <- delta[index,,drop=FALSE]
  batch <- list((x[,1:2]+x[,5:6])/2,(x[,3:4]+x[,7:8])/2)
  records <- list()
  for (train in 1:2) for (h in 1:2) {
    # Each integer thousandth contributes .1 points before averaging
    # the two sex-matched differences, hence a .05 point rank grid.
    score <- round(batch[[train]][,h]*20)
    weights <- quarter_weights(r,score,n)
    test <- 3-train
    column <- 2*(test-1)+1
    z <- cbind(train=batch[[train]][,h],within_M=batch[[train]][,1],M=batch[[test]][,1],
           M_F=x[,column],M_M=x[,column+4],within_H=batch[[train]][,2],H=batch[[test]][,2],
           H_F=x[,column+1],H_M=x[,column+5])
    values <- rowsum(z*weights,r,reorder=FALSE)
    stopifnot(min(values[,"train"])> -1e-7,all(abs(values[,"M"]-(values[,"M_F"]+values[,"M_M"])/2)<1e-8),
       all(abs(values[,"H"]-(values[,"H_F"]+values[,"H_M"])/2)<1e-8))
    records[[length(records)+1L]] <- data.frame(chrom=chr,panel,window,key=as.character(id),n,
                              train_batch=train,sort=c("M","H")[h],values,row.names=NULL)
  }
  do.call(rbind,records)
}

# The baseline uses one control per adult batch. Reserve the other
# control and its sex-matched mutant for the response calculation.
# Two ways of weighting are kept. A site can count equally with every
# other site or receive 1/n of its region's vote.
baseline_bins <- function(chr,panel,window,sites,ctrl_total,delta,edges) {
  index <- sites$index
  weights <- 1/sites$n[sites$region]
  x <- delta[index,,drop=FALSE]
  rows <- list()
  for (i in c(1L,3L)) for (j in c(2L,4L)) {
    training <- c(4L-i,6L-j)
    stopifnot(!any(training %in% c(i,j)))
    base <- (ctrl_total[index,training[1]]+ctrl_total[index,training[2]])/2
    group <- findInterval(base,edges)
    bins <- length(edges)-1L
    stopifnot(all(group>=1 & group<=bins))
    m1 <- x[,2*i-1]
    m2 <- x[,2*j-1]
    h1 <- x[,2*i]
    h2 <- x[,2*j]
    M <- (m1+m2)/2
    H <- (h1+h2)/2
    terms <- cbind(length=1,base,M,H,S=M+H,M2=m1*m2,H2=h1*h2,
                   MH=(m1*h2+h1*m2)/2,S2=(m1+h1)*(m2+h2))
    for (weighting in c("locus","dyad")) {
      total <- matrix(0,bins,ncol(terms),dimnames=list(NULL,colnames(terms)))
      z <- rowsum(if (weighting=="locus") terms*weights else terms,group)
      total[as.integer(rownames(z)),] <- z
      rows[[length(rows)+1L]] <- data.frame(chrom=chr,panel,window,weighting,pair1=i-1L,pair2=j-1L,
                 low=head(edges,-1),high=tail(edges,-1),total,n=tabulate(group,bins))
    }
  }
  do.call(rbind,rows)
}
