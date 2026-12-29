# 65_gst_young/library_contrasts.R
# The sampling unit for a biological contrast is the pooled library.
# Provide measurements in the same order as the metadata. Each row
# in an optional deletion matrix omits the same chromosome across runs.
runs <- c("a250917","a250724","a260404","P13","P12")
group_positions <- function(lib,run) {
  list(ctrl=which(lib$group==run & lib$genotype=="ctrl"),
       mut=which(lib$group==run & lib$genotype=="mut"))
}
difference <- function(x,idx) mean(x[idx$mut])-mean(x[idx$ctrl])
difference_by_row <- function(y,idx) {
  rowMeans(y[,idx$mut,drop=FALSE])-rowMeans(y[,idx$ctrl,drop=FALSE])
}
jackknife <- function(estimate,replicates) {
  n <- length(replicates)
  se <- sqrt((n-1)/n*sum((replicates-mean(replicates))^2))
  width <- qt(.975,n-1)*se
  data.frame(jk_lo=estimate-width,jk_hi=estimate+width)
}
# Enumerate every way to assign this many mutant labels. The
# two-sided tail includes ties to the study's 1e-12 rounding guard.
relabel <- function(x,idx) {
  y <- x[c(idx$ctrl,idx$mut)]
  positive <- combn(seq_along(y),length(idx$mut))
  delta <- apply(positive,2,function(i) mean(y[i])-mean(y[-i]))
  data.frame(assignment=apply(positive,2,function(i) paste(i,collapse=",")),delta=delta,
             in_tail=abs(delta)>=abs(difference(x,idx))-1e-12)
}
welch_contrast <- function(x,lib,weights) {
  estimate <- 0
  terms <- df <- numeric()
  for (run in names(weights)) {
    i <- group_positions(lib,run)
    estimate <- estimate+weights[run]*difference(x,i)
    for (group in c("mut","ctrl")) {
      y <- x[i[[group]]]
      if (length(y)<2L) return(data.frame(estimate,lo=NA_real_,hi=NA_real_,df=NA_real_,row.names=NULL))
      terms <- c(terms,weights[run]^2*var(y)/length(y))
      df <- c(df,length(y)-1L)
    }
  }
  variance <- sum(terms)
  effective <- variance^2/sum(terms^2/df)
  width <- qt(.975,effective)*sqrt(variance)
  data.frame(estimate,lo=estimate-width,hi=estimate+width,df=effective,row.names=NULL)
}
# Leave the total library denominator fixed in the deletion analysis.
# For relative effects, drop the same chromosome from the denominator.
peak_measures <- function(counts,chrom,target,comparator,depth) {
  x <- colSums(counts[target,,drop=FALSE])
  y <- colSums(counts[comparator,,drop=FALSE])
  total <- rbind(lib=log2(x/depth),rel=log2(x/y))
  per_chrom <- function(use) {
    out <- matrix(0,length(autosomes),ncol(counts),dimnames=list(autosomes,colnames(counts)))
    z <- rowsum(counts[use,,drop=FALSE],chrom[use])
    out[rownames(z),] <- z
    out
  }
  a <- sweep(-per_chrom(target),2,x,"+")
  b <- sweep(-per_chrom(comparator),2,y,"+")
  stopifnot(all(a>0),all(b>0))
  list(total=total,lib=log2(sweep(a,2,depth,"/")),rel=log2(a/b),target=x,comparator=y)
}
