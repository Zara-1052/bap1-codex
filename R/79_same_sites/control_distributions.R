# 79_same_sites/control_distributions.R
# A 500 bp tile is the observational unit. Hold each matched weight fixed.
# Return all four levels, both genotype effects and the two changes of age
# for each chemical form before any averaging.
window_outcomes <- function(dna,rows,job) {
  out <- list()
  for (quantity in c("total","mc","hmc")) {
    labels <- paste0(quantity,job$test-1L)
    x <- as.matrix(dna[rows,labels])
    early <- x[,2]-x[,1]
    adult <- x[,4]-x[,3]
    y <- cbind(x,early,adult,x[,3]-x[,1],x[,4]-x[,2],adult-early)
    colnames(y) <- paste(quantity,development_terms,sep="_")
    out[[quantity]] <- y
  }
  do.call(cbind,out)
}
# Collapse ties before integrating the absolute difference of the two
# weighted CDFs. The integral is a Wasserstein distance in the input units.
compare_distributions <- function(y,weight,kr) {
  levels <- sort(unique(y))
  index <- match(y,levels)
  by_level <- rowsum(cbind(KR=weight*kr,Ac=weight*(!kr)),index)
  gap <- cumsum(by_level[,1]-by_level[,2])
  stopifnot(abs(tail(gap,1))<1e-9)
  distance <- sum(abs(head(gap,-1))*diff(levels))
  result <- list(max_cdf_distance=max(abs(gap)),wasserstein=distance)
  for (arm in c("KR","Ac")) {
    use <- kr==(arm=="KR")
    z <- y[use]
    w <- weight[use]
    i <- order(z)
    cumulative <- cumsum(w[i])/sum(w)
    stopifnot(abs(sum(w)-1)<1e-9,min(w)>0)
    mu <- sum(z*w)
    # Inverse empirical CDF. Do not interpolate between cut points.
    values <- vapply(c(.1,.5,.9),function(q) z[i[which(cumulative>=q)[1]]],0.0)
    stats <- c(n=length(z),mean=mu,sd=sqrt(sum(w*(z-mu)^2)),p10=values[1],p50=values[2],p90=values[3])
    result[paste(arm,names(stats),sep="_")] <- as.list(stats)
  }
  list(stats=as.data.frame(result),curve=data.frame(level=levels,KR=cumsum(by_level[,1]),
                                                Ac=cumsum(by_level[,2]),gap))
}
# Reconstruct bins from the four held-out predictions. Flattening the
# original labels may leave gaps in the saved integers after selection.
check_prediction_bins <- function(w,location,job,predictions) {
  name <- paste0("gain_quadratic_",job$screen,"_",job$sex,".rds")
  model <- readRDS(file.path(predictions,name))
  i <- match(w$site,model$site)
  stopifnot(!anyNA(i),all(model$chrom[i]==location$chrom),all(model$start[i]==location$start))
  pred <- model[i,c("pred_p12","pred_adult","pred_p12h","pred_adulth")]
  bins <- floor(sweep(as.matrix(pred),2,c(10,10,5,5),"/"))
  labels <- do.call(paste,as.data.frame(bins))
  mapping <- unique(data.frame(label=labels,cell=w$cell))
  stopifnot(!anyDuplicated(mapping$label),!anyDuplicated(mapping$cell))
  gap <- rowsum(ifelse(w$case,w$weight,-w$weight),labels)
  stopifnot(sum(abs(gap))<1e-5)
  data.frame(prediction_bins=nrow(mapping),sum_abs_weight_imbalance=sum(abs(gap)))
}
