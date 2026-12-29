# 79_same_sites/laptop_estimates.R
# Refit with only the part of the forward-minus-reverse DNMT3A score
# left over after adjusting for the other scores. This approach avoids
# the multivariate outcome fit used for the main transfer in 79g.
partial_slope <- function(x,both,chrom,weight) {
  stopifnot(nrow(x)==length(chrom),nrow(both)==nrow(x),length(weight)==nrow(x),
            all(weight>0),all(is.finite(both)),dim(both)[2]==2L)
  difference <- both[,1, ]-both[,2, ]
  center <- (both[,1, ]+both[,2, ])/2
  z <- cbind(1,x[,-1])
  result <- lapply(0:19,function(c) {
    w <- weight*(chrom!=c)
    w <- w/sum(w)
    prediction <- z %*% solve(crossprod(z*w,z),crossprod(z*w,x[,1]))
    residual <- w*(x[,1]-drop(prediction))
    total <- sum(residual*x[,1])
    if (total<=0) stop("No residual DNMT3A variation after omission ",c)
    c(colSums(center*w),colSums(difference*residual)/total)
  })
  y <- do.call(rbind,result)
  dimnames(y) <- list(c("full",autosomes),
             unlist(lapply(c("mean","slope"),function(s) paste(colnames(center),"d",s,sep="_"))))
  y
}
# The full-window calculation retains every CpG entering the original
# tile. It does not restrict to positions in the sampled strand archive.
whole_window <- function(dna,test,rows,weight) {
  chrom <- match(dna$chrom[rows],autosomes)
  quantities <- lapply(c("total","mc","hmc"),function(field) {
    q <- as.matrix(dna[rows,paste0(field,test-1L)])
    early <- q[,2]-q[,1]
    adult <- q[,4]-q[,3]
    y <- cbind(q,early,adult,adult-early)
    colnames(y) <- paste(field,c("P12_ctrl","P12_mut","adult_ctrl","adult_mut","P12","adult","interaction"),sep="_")
    y
  })
  y <- do.call(cbind,quantities)
  stopifnot(all(is.finite(y)))
  avg <- do.call(rbind,lapply(0:19,function(c) {
    w <- weight*(chrom!=c)
    colSums(y*w)/sum(w)
  }))
  rownames(avg) <- c("full",autosomes)
  avg
}
# Keep the full and omitted estimates for each assignment in a group.
# The eight repeated measurements of an adult contrast collapse to four.
summarize_local <- function(profiles,arm,mode,jobs) {
  y <- lapply(profiles,"[[",paste(mode,arm))
  mean <- Reduce("+",y)/8
  estimates <- genomic_interval(mean)
  names(estimates)[1] <- "item"
  keys <- vapply(jobs,function(j) paste0(j$sex,3L-j$adult),"")
  observed <- do.call(rbind,lapply(y,function(v) v[1, ,drop=FALSE]))
  ids <- grep("_d_(mean|slope)$",colnames(mean))
  pairs <- rowsum(observed[,ids,drop=FALSE],keys)/2
  for (id in rownames(pairs)) estimates[ids,id] <- pairs[id, ]
  data.frame(mode,arm,estimates)
}
