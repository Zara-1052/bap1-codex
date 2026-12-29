# 48_inside_genes/summit_counts.R
# Each genomic interval contributes its own observations. If two summits
# share CpGs, keep their separate queries. Pieces of one landmark are disjoint.
source("48_inside_genes/gene_pieces.R")
source("shared/dyad_counts.R")

# Each row of intervals has a landmark label, a chromosome and BED endpoints.
# selected is a logical vector aligned to the common, positive-depth CpGs.
regional_dna <- function(intervals,raw,selected,scope) {
  sites <- which(selected)
  target <- site_bounds(raw$pos[sites],intervals$start,intervals$end)
  reference <- site_bounds(raw$reference,intervals$start,intervals$end)
  landmarks <- unique(intervals$landmark)
  parent <- match(intervals$landmark,landmarks)
  group <- rep(parent,target$n)
  observed <- sites[rep(target$left,target$n)+sequence(target$n)]
  count <- tabulate(group,nbins=length(landmarks))
  combine <- function(x) as.vector(rowsum(as.numeric(x),parent,reorder=FALSE))
  ref_count <- combine(reference$n)
  stopifnot(all(count<=ref_count),sum(count)==length(observed))

  # Preserve a row of missing measurements for empty regions. With
  # read weights, sum the integer numerator and denominator separately.
  sum_by_site <- function(values) {
    combined <- rowsum(values,group)
    result <- matrix(0,length(landmarks),ncol(values))
    result[as.integer(rownames(combined)), ] <- combined
    result
  }
  depth <- raw$depth[observed,,drop=FALSE]
  exposure <- sum_by_site(depth)
  signals <- list()
  for (mark in c("total","mc","hmc")) {
    n <- raw$counts[[mark]][observed,,drop=FALSE]
    if (scope=="reads") {
      values <- 100*sum_by_site(n)/exposure
    } else {
      values <- 100*sum_by_site(n/depth)/count
    }
    values[count==0, ] <- NA_real_
    signals[[mark]] <- values
  }
  profiles <- do.call(cbind,signals)[,as.vector(t(matrix(1:48,nrow=16)))]
  colnames(profiles) <- pool_columns
  stopifnot(all(complete.cases(profiles)==(count>0)),all(is.na(profiles[count==0, ])),
            min(profiles,na.rm=TRUE)>=0,max(profiles,na.rm=TRUE)<=100.00001)

  # Check the first and most densely observed landmarks using explicit
  # coordinate predicates instead of the two boundary searches.
  for (k in unique(c(1L,which.max(count)))) {
    take <- rep(FALSE,length(raw$pos))
    for (piece in which(parent==k))
      take <- take | (raw$pos>=intervals$start[piece] & raw$pos<intervals$end[piece])
    i <- which(selected & take)
    stopifnot(length(i)==count[k])
    if (length(i)) for (mark in names(signals)) {
      d <- raw$depth[i,,drop=FALSE]
      numerator <- raw$counts[[mark]][i,,drop=FALSE]
      answer <- if (scope=="reads") colSums(numerator)/colSums(d) else colMeans(numerator/d)
      stopifnot(max(abs(100*answer-signals[[mark]][k, ]))<1e-9)
    }
  }
  data.frame(landmark=landmarks,profiles,n=count,nref=ref_count,coverage_mean=rowMeans(exposure),
             bp=combine(intervals$bp),cre=combine(intervals$cre)>0,artifact=combine(intervals$artifact)>0,
             gap=combine(intervals$gap)>0,chrom=intervals$chrom[1],scope)
}
