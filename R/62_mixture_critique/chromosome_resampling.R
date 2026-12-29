# 62_mixture_critique/chromosome_resampling.R
# The 19 chromosomes are the resampling units. The first row includes
# every autosome exactly once. Reuse each draw across arms and screens.
chromosome_draws <- function(seed=986412L,n=5000L) {
  np <- reticulate::import("numpy",convert=FALSE)
  random <- np$random$default_rng(as.integer(seed))
  counts <- array_from_file(random$multinomial(19L,rep(1/19,19L),size=as.integer(n)))
  result <- rbind(rep(1L,19L),counts)
  stopifnot(all(rowSums(result)==19L))
  result
}
interval <- function(x) unname(quantile(x[-1L],c(.025,.975),type=7))

# Rank on the screening batch only, using both sexes equally. Keep
# original sorted tile order within exact ties.
rank_group <- function(windows,libraries,lab,code,arm) {
  ctrl <- screen_pools(libraries,code,"adult","control",held=FALSE)
  mut <- screen_pools(libraries,code,"adult","mutant",held=FALSE)
  delta <- rowMeans(lab[,mut])-rowMeans(lab[,ctrl])
  direction <- if (arm=="B") delta else -delta
  eligible <- which(windows$arm==arm & windows[[paste0("gain",code)]])
  eligible[order(-direction[eligible],method="radix")]
}
choose_fraction <- function(i,pct) i[seq_len(ceiling(length(i)*pct/100))]

# Sum the eligible window means separately by chromosome. A chromosome
# with no supporting window contributes zero to both numerator and denominator.
chromosome_means <- function(chrom,values,draws,weight=rep(1,length(chrom))) {
  stopifnot(all(chrom %in% 1:19),length(chrom)==nrow(values),length(weight)==length(chrom),
            all(is.finite(values)),all(weight>0))
  totals <- rowsum(cbind(windows=weight,values*weight),chrom,reorder=FALSE)
  stats <- matrix(0,19L,ncol(totals),dimnames=list(NULL,colnames(totals)))
  stats[as.integer(rownames(totals)),] <- totals
  samples <- draws%*%stats
  if (any(samples[,1]==0)) stop("No supported sites in draw ",which(samples[,1]==0)[1]-1L)
  means <- samples[,-1L,drop=FALSE]/samples[,1]
  stopifnot(max(abs(means[1,]-colSums(values*weight)/sum(weight)))<1e-9)
  list(stats=stats,means=means)
}
# Use the saved rounded sums to reconstruct the historical input to a
# separate downstream optimization. Retain full precision in every primary table.
model_table <- function(name) {
  pd <- reticulate::import("pandas",convert=FALSE)
  d <- reticulate::py_to_r(pd$read_csv(file.path(out,name),sep="\t",low_memory=FALSE))
  as.data.frame(d)
}
aggregate_draws <- function(sums,fields,draws) {
  stopifnot(identical(sort(as.integer(sums$chrom)),1:19))
  x <- as.matrix(sums[match(1:19,sums$chrom),c("windows",fields)])
  selected <- draws%*%x
  stopifnot(min(selected[,1])>0)
  selected[,-1L,drop=FALSE]/selected[,1]
}
