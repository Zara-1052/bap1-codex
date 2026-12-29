# 68_orientation/match_words.R
# Each entry is a set of sites with the same orientation of the
# same sequence and, where required, the same two chemistry bins.
source("68_orientation/oriented_rates.R")

# Keep only strata that could contribute. Removing a chromosome can
# destroy overlap, but cannot create overlap where there was none.
matching_cells <- function(key,loss,chrom,y,unmatched=FALSE) {
  labels <- sort(unique(key))
  id <- match(key,labels)
  present <- if (unmatched) rep(TRUE,length(labels)) else
    tabulate(id[!loss],length(labels))>0L & tabulate(id[loss],length(labels))>0L
  eligible <- present[id]
  labels <- labels[present]
  id <- match(key[eligible],labels)
  # Gain is the first cell, loss the next, for each ordered key.
  group <- 2L*id-1L+as.integer(loss[eligible])
  cells <- grouped_totals(group,cbind(n=1,y[eligible,,drop=FALSE]),2L*length(labels))
  list(key=labels,words=labels%%4096L+1L,group=group,sites=which(eligible),chrom=chrom[eligible],
       total=cells,base=table(factor(chrom,levels=1:19),factor(loss,levels=c(FALSE,TRUE))))
}
# Use the paired support after the omission. A cell with 10 gain
# dyads and 3 loss dyads contributes 3 observations to both arms.
weight_cells <- function(cells,y,omit,unmatched=FALSE) {
  total <- cells$total
  base <- colSums(cells$base)
  if (omit>0L) {
    removed <- which(cells$chrom==omit)
    ij <- cells$sites[removed]
    omitted <- grouped_totals(cells$group[removed],cbind(n=1,y[ij,,drop=FALSE]),nrow(total))
    total <- total-omitted
    base <- base-cells$base[omit,]
  }
  size <- matrix(total[,"n"],ncol=2L,byrow=TRUE)
  common <- pmin(size[,1],size[,2])
  weight <- if (unmatched) size else cbind(common,common)
  factor <- ratio_or_zero(weight,size)
  block <- total*as.vector(t(factor))
  z <- grouped_totals(rep(cells$words,each=2L)*2L-rep(1:0,length(cells$words)),block,8192L)
  gain <- z[seq(1,8192,2),]
  loss <- z[seq(2,8192,2),]
  if (!unmatched) stopifnot(max(abs(gain[,"n"]-loss[,"n"]))<1e-8)
  list(gain=gain,loss=loss,base=unname(base),support=colSums(size*(weight>0)),cells=colSums(weight>0),
       effective=colSums(weight)^2/colSums(weight*factor))
}

# Fit on sums within each word. A directional comparison depends on
# the sign of its preference and uses both strand means separately.
word_contrasts <- function(z,x,classes) {
  w <- z[,"n"]
  total <- sum(w)
  plus <- z[,paste0("plus_",orientation_measures)]
  minus <- z[,paste0("minus_",orientation_measures)]
  difference <- plus-minus
  level <- (plus+minus)/2
  colnames(level) <- colnames(difference) <- orientation_measures
  means <- c(colSums(level),colSums(z[,c("other_T","other_H")]))/total
  result <- c(matched=total,motifs=sum(w>0),setNames(means,paste0("mean_",names(means))))
  gram <- crossprod(x*w,x)
  xy <- crossprod(x,difference)
  stopifnot(total>0,kappa(gram,exact=TRUE)<1e4)
  models <- list(adjusted=solve(gram,xy),marginal=xy/diag(gram))
  for (model in names(models)) {
    coefficients <- models[[model]]
    labels <- outer(rownames(coefficients),colnames(coefficients),paste,sep="_")
    result <- c(result,setNames(as.vector(coefficients),paste0(model,"_",labels)))
  }
  for (class in orientation_sets) {
    keep <- classes$use[,class]
    toward <- classes$direction[keep,class]
    n <- sum(w[keep])
    if (n<=0) stop("No shared support for ",class)
    gap <- colSums(toward*difference[keep,])/n
    middle <- colSums(level[keep,])/n
    high <- middle+gap/2
    low <- middle-gap/2
    # Both bounds are on the gap in T. The smaller contrast permits
    # all failed calls to be modified on the partner side only.
    show <- c("T","H","M","fail")
    values <- c(n=n,motifs=sum(w[keep]>0),gap,
       setNames(high[show],paste0(show,"_high")),setNames(low[show],paste0(show,"_low")),
       min_gap=unname(high["minT"]-low["maxT"]),max_gap=unname(high["maxT"]-low["minT"]),
       dA=sum(w[keep]*toward*x[keep,"A"])/n,dTM=sum(w[keep]*toward*x[keep,"TM"])/n)
    result <- c(result,setNames(values,paste(class,names(values),sep="_")))
  }
  result
}
