# 68_tissues/shared_assays.R
# Compare rates at exactly the same reference positions. The two
# technical runs of each cerebellum supply one mouse-level rate.
source("68_tissues/ace_inputs.R")
assays <- c(mouse_ids,"mice",ace_names)
types <- c("H","depth")
response_names <- as.vector(outer(assays,types,function(id,type) paste(type,id,sep="_")))
assay_methods <- c("within_tile","same_dyad","same_4mer","same_6mer","same_8mer")
# Preserve library and strand axes, including both strands of ESC
# controls that have a positive depth requirement in the shared design.
joint_ace <- function(chr,idx,order=ace_names) {
  v <- array(0L,c(length(idx),3,2,2),dimnames=list(NULL,order,c("plus","minus"),ace_fields))
  for (id in order) v[,id,,] <- ace_counts(chr,id)[idx,,,drop=FALSE]
  v
}
assay_measurements <- function(raw,ace,i) {
  counts <- mouse_counts(raw[i,,,,drop=FALSE])
  depth <- counts[,,,1]+counts[,,,2]+counts[,,,3]
  h <- counts[,,,1]/depth
  calls <- ace[i,,,1]
  coverage <- ace[i,,,2]
  stopifnot(min(depth)>=10L,min(coverage)>0L)
  side <- function(j) {
    pct <- 100*cbind(h[,,j],(h[,1,j]+h[,2,j])/2,calls[,,j]/coverage[,,j])
    n <- cbind(depth[,,j],(depth[,1,j]+depth[,2,j])/2,coverage[,,j])
    v <- cbind(pct,n)
    colnames(v) <- response_names
    v
  }
  list(plus=side(1),minus=side(2))
}

# The normal per-site predictor and its displacement are always
# defined on mm10. Orient the score in the same way as the response.
assay_predictors <- function(d,profile,i,kind) {
  cbind(sequence_matrix(profile,d$words[i],kind),
        shifted_TM=sequence_matrix(profile,d$shift[i],kind)[,"TM"])
}
# The time course defines windows. Keep the full window weights for
# the direct strong-orientation calculation. For motif centering take
# a weighted mean inside each oriented word *and chromosome*.
assay_moments <- function(x,y,g,method,words=NULL) {
  n <- rle(g)$lengths
  stopifnot(min(n)>=2L,!is.unsorted(g))
  w <- rep(1/n,n)
  z <- cbind(x,y)
  if (method=="within_tile") {
    id <- rep(seq_along(n),n)
    centered <- z-(rowsum(z,id,reorder=FALSE)/n)[id,]
  } else if (method=="same_dyad") {
    centered <- z
  } else {
    group <- match(words,unique(words))
    total <- rowsum(w*z,group,reorder=FALSE)
    mass <- as.vector(rowsum(w,group,reorder=FALSE))
    centered <- z-(total/mass)[group,]
  }
  strong <- abs(x[,"TM"])>=1
  support <- w*strong
  list(cov=crossprod(w*centered,centered),mean=setNames(as.vector(crossprod(w,z)),colnames(z)),
       sums=c(sum(w),sum(strong),sum(support)),
       strong=setNames(as.vector(crossprod(support*sign(x[,"TM"]),z)),colnames(z)))
}
