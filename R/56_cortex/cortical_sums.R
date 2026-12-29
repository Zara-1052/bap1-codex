# 56_cortex/cortical_sums.R
# Measure a strand gap in each stage and genotype. Use a separate
# coefficient for each A, B, TM, D1, shifted A and shifted TM score.
source("56_cortex/cortical_selection.R")
cortex_sums <- "56_cortex/contributions"
read_cortex_sums <- function(chr) readRDS(file.path(cortex_sums,paste0(chr,".rds")))
cortex_scores <- function(sites) {
  p <- orientation_scores(0:4095)
  design <- cbind(1,p[sites$code+1L,c("A","B","TM","D1")],p[sites$shift+1L,c("A","TM")])
  dimnames(design) <- list(NULL,cortex_terms)
  a <- design[,"A"]
  b <- sign(a)*design[,"TM"]
  # The cortical shifted control uses an A difference of at least
  # two SD, without a restriction on oxidation preference.
  direction <- cbind(strong=sign(a)*(abs(a)>=2),aligned=sign(a)*(abs(a)>=1 & b>=.5),
       opposed=sign(a)*(abs(a)>=1 & b<= -.5),shifted=sign(design[,"shiftA"])*(abs(design[,"shiftA"])>=2))
  list(x=design,direction=direction)
}
# Average per-library fractions, never across libraries before
# division. The two P39 cKO pools have equal weight at each site.
cortical_means <- function(rates,groups) {
  values <- lapply(groups,function(indices) {
    z <- rates[,indices[1],]
    for (j in indices[-1L]) z <- z+rates[,j,]
    z/length(indices)
  })
  list(forward=do.call(cbind,lapply(values,function(z) z[,1])),
       reverse=do.call(cbind,lapply(values,function(z) z[,2])))
}
# Use the same written sequence to orient all experimental groups.
# Exactly one modified draw contributes in one of two directions.
signed_sums <- function(plus,minus,direction) {
  use <- which(direction!=0)
  swap <- direction[use]<0
  high <- plus[use,,drop=FALSE]
  low <- minus[use,,drop=FALSE]
  high[swap,] <- minus[use[swap],,drop=FALSE]
  low[swap,] <- plus[use[swap],,drop=FALSE]
  measures <- list(high=high,low=low,gap=high-low,positive=high*(1-low),negative=low*(1-high))
  sums <- vapply(measures,function(m) 100*colSums(m),numeric(ncol(plus)))
  columns <- as.vector(outer(0:(ncol(plus)-1L),names(measures),function(i,label) paste0(label,i)))
  c(n=length(use),setNames(as.numeric(sums),columns))
}
cortical_contribution <- function(i,means,scores,late_only,check=FALSE) {
  cols <- if (late_only) 3:4 else 1:4
  x <- scores$x[i,,drop=FALSE]
  plus <- means$forward[i,cols,drop=FALSE]
  minus <- means$reverse[i,cols,drop=FALSE]
  stopifnot(length(i)>=12L,all(is.finite(plus)),all(is.finite(minus)),min(plus,minus)>=0,max(plus,minus)<=1)
  gap <- 100*(plus-minus)
  matrix <- crossprod(cbind(x,gap))
  if (check) {
    beta <- solve(matrix[1:7,1:7],matrix[1:7,-(1:7)])
    stopifnot(max(abs(lm.fit(x,gap)$coefficients-beta))<1e-7)
  }
  # Keep the two unused rows and columns at zero for a P39-only
  # screen. In that case columns 8 and 9 represent the two P39 groups.
  stored <- base::matrix(0,11L,11L)
  stored[seq_len(nrow(matrix)),seq_len(ncol(matrix))] <- matrix
  level <- 100*(plus+minus)/2
  all <- c(n=length(i),setNames(colSums(level),paste0("mean",0:(ncol(level)-1L))))
  records <- list(all=all)
  for (rule in oriented_classes) records[[rule]] <- signed_sums(plus,minus,scores$direction[i,rule])
  list(gram=stored,levels=dplyr::bind_rows(lapply(records,as.list),.id="mode"))
}
