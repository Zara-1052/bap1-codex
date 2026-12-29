# 68_rank/affine_restriction.R
# A matrix has columns T mean, H mean, H difference and T difference.
# Under equal true T, only three latent quantities can vary by group.
# For a fixed affine caller the four columns of measured differences
# are linearly dependent. The determinant is then zero in expectation
# under independent sampling of the group means in the specified folds.
source("68_rank/reference_groups.R")
fold_sets <- (0:18)%%5L+1L
rotations <- do.call(rbind,lapply(0:4,function(start)
    rbind((start+0:4)%%5L+1L,(start-0:4)%%5L+1L)))
colnames(rotations) <- c(rank_names[1:4],"trajectory")
stopifnot(all(apply(rotations,1,function(z) all(sort(z)==1:5))))

# Expand a 3 by 3 determinant in parallel over words. The first,
# second and third rows are reference-minus-quiet differences.
minor3 <- function(a,b,c) {
  a[,1]*(b[,2]*c[,3]-b[,3]*c[,2])-
    a[,2]*(b[,1]*c[,3]-b[,3]*c[,1])+
    a[,3]*(b[,1]*c[,2]-b[,2]*c[,1])
}
reference_minors <- function(a,b,c) {
  values <- vapply(1:4,function(j) {
    (-1)^(4L+j)*minor3(a[,-j,drop=FALSE],b[,-j,drop=FALSE],c[,-j,drop=FALSE])
  },numeric(nrow(a)))
  colnames(values) <- rank_axes
  values
}

# Keep each chromosome within one fold. Deleting a chromosome
# does not rotate the remaining chromosomes into new positions.
pool_folds <- function(chromosomes,fold=fold_sets) {
  lapply(1:5,function(j) Reduce("+",chromosomes[fold==j]))
}
# Each word has four reference profiles from distinct folds. Use
# the fifth fold for the age contrast. Take ratios only *after*
# summing signed determinants to avoid division by tiny single minors.
rank_statistics <- function(folds,classes) {
  means <- lapply(folds,function(total) {
    n <- total[,,"n"]
    list(n=n,average=sweep(total[,,-1],c(1,2),replace(n,n==0,1),"/"))
  })
  subsets <- seq_len(nrow(rotations))
  row_word <- rep(1:4096,times=length(subsets))
  lookup <- function(j,k,cols=NULL) {
    do.call(rbind,lapply(subsets,function(i) {
      z <- means[[rotations[i,j]]]
      if (is.null(cols)) return(matrix(z$n[k,],ncol=1))
      z$average[k,,cols]
    }))
  }
  valid <- Reduce("&",lapply(1:4,function(j) lookup(j,j)>=5))[,1]
  records <- list()
  for (base in rank_bases) {
    fields <- paste(base,rank_axes,sep="_")
    quiet <- lookup(1,1,fields)
    m <- lookup(2,2,fields)-quiet
    minus <- lookup(3,3,fields)-quiet
    plus <- lookup(4,4,fields)-quiet
    cof <- reference_minors(m,minus,plus)
    den <- cof[,4]
    for (k in seq_along(age_screens)) {
      gain <- 3L+2L*k
      loss <- gain+1L
      gap <- lookup(5,gain,fields)-lookup(5,loss,fields)
      weight <- as.vector(pmin(lookup(5,gain),lookup(5,loss)))*valid
      determinant <- rowSums(cof*gap)
      for (class in colnames(classes$use)) {
        w <- weight*classes$use[row_word,class]
        direction <- classes$direction[row_word,class]
        mass <- sum(w)
        numerator <- sum(w*direction*determinant)
        denominator <- sum(w*den)
        if (mass<=0 || denominator<=0) stop("Unstable reference for ",class," ",base," ",age_screens[k])
        contexts <- sum(rowSums(matrix(w,nrow=4096))>0)
        records[[length(records)+1L]] <- data.frame(split=age_screens[k],group=class,base,
            weight=mass/nrow(rotations),contexts,numerator=numerator/mass,denominator=denominator/mass,
            signed_fraction=denominator/sum(w*abs(den)),positive_fraction=sum(w*(den>0))/mass,
            measured_gap=100*sum(w*direction*gap[,4])/mass,
            weighted_gap=100*sum(w*direction*gap[,4]*den)/denominator,
            residual=100*numerator/denominator)
      }
    }
  }
  dplyr::bind_rows(records)
}
