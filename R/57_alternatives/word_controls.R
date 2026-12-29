# 57_alternatives/word_controls.R
# Recover the depth and methylated counts from the same adult pools.
# The other batch sets a reference based on the amount of 5mCG or T.
source("57_alternatives/pool_assignments.R")
control_subsets <- function(screen,masks,counts,depth) {
  k <- as.integer(substr(screen,2,2))
  select <- c(k,k+2L)
  pool <- function(x) cbind(ctrl=rowSums(x[,select]),mut=rowSums(x[,select+4L]))
  n <- pool(depth)
  mc <- pool(counts[,,1])/n
  total <- pool(counts[,,3])/n
  out <- list(stable=masks$stable)
  eligible <- masks$stable & pmin(n[,1],n[,2])>=10L
  for (cutoff in c(70,80,90)) out[[paste0("high_M",cutoff)]] <- eligible & pmin(mc[,1],mc[,2])>=cutoff/100
  out$low_T10 <- eligible & pmax(total[,1],total[,2])<=.10
  out
}

# Each written word receives identical mass in the two arms. A
# reference-only word receives zero. Recount after each omission.
matched_words <- function(word,reference,chrom,y) {
  code <- match(word,sort(unique(word)))
  n <- max(code)
  id <- code+n*as.integer(reference)
  k <- ncol(y)
  keep <- c("gain","reference")
  estimates <- array(NA_real_,c(20,2,k),dimnames=list(c("full",autosomes),keep,colnames(y)))
  for (drop in 0:19) {
    rows <- which(chrom!=drop)
    size <- matrix(tabulate(id[rows],2L*n),n,2L)
    mass <- pmin(size[,1],size[,2])
    stopifnot(sum(mass)>0)
    weights <- mass/pmax(size,1)
    site_weight <- weights[id[rows]]/sum(mass)
    for (arm in 1:2) {
      use <- reference[rows]==(arm==2)
      estimates[drop+1,arm,] <- colSums(y[rows[use],,drop=FALSE]*site_weight[use])
    }
    if (drop==0L) {
      frequency <- size*(weights>0)
      effective <- sum(mass)^2/colSums(weights^2*size)
      info <- data.frame(words=sum(mass>0),mass=sum(mass),
         gain_eligible=sum(size[,1]),gain_matched=sum(frequency[,1]),gain_effective=effective[1],
         reference_eligible=sum(size[,2]),reference_matched=sum(frequency[,2]),reference_effective=effective[2])
      full <- site_weight
    }
  }
  stopifnot(max(abs(estimates[,1,c("A","TET")]-estimates[,2,c("A","TET")]))<1e-10)
  list(values=list(gain=estimates[,1,],reference=estimates[,2,],difference=estimates[,1,]-estimates[,2,]),
       weights=full,support=info)
}
