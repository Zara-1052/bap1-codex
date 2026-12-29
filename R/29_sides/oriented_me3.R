# 29_sides/oriented_me3.R
# Carry the site order from 29s01 into every comparison. Populations
# that dropped sites receive zero mass on excluded rows.
source("29_sides/flank_panels.R")
side_modes <- c("plot","map30","unique","mono","short","long")
side_groups <- c("driver","region","model","frac","scope")
side_assignments <- function() {
  initial <- fread(file.path(side_root,"side_weights.tsv.gz"))[,scope:="complete"]
  refits <- fread(file.path(side_root,"side_refit_weights.tsv.gz"))[scope!="complete"]
  all <- rbind(initial,refits,use.names=TRUE)
  stopifnot(!anyDuplicated(all,by=c(side_groups,"landmark")))
  split(all,by=side_groups,sorted=TRUE)
}
side_mass <- function(w,d) {
  i <- match(w$landmark,d$landmark)
  if (anyNA(i)) stop("Absent site ",w$landmark[which(is.na(i))[1L]])
  y <- matrix(0,nrow(d),2L,dimnames=list(d$landmark,directions))
  y[i,] <- as.matrix(w[,.(left,right)])
  stopifnot(!anyDuplicated(i),min(y)>=0,all(abs(colSums(y)-.5)<1e-10))
  y
}
# Keep the mass of a site fixed across all three distance bands.
# A probability of one-half means no tendency for H3K27me3 to be
# higher on the selected flank. Report probability minus one-half
# internally so tied observations have exactly zero contribution.
oriented_signals <- function(values,mass,pseudo,bootstrap) {
  a <- mass[,1L]
  b <- mass[,2L]
  l <- values$left
  r <- values$right
  upper <- a*l+b*r
  lower <- b*l+a*r
  logdiff <- (a-b)*(log2(l+pseudo)-log2(r+pseudo))
  centered <- .5*(a-b)*sign(l-r)
  high <- colSums(upper)
  low <- colSums(lower)
  stopifnot(min(high,low)>0)
  observed <- list(ratio=log2(high/low),meanlog=colSums(logdiff),probability=colSums(centered))
  total <- as.vector(bootstrap(a+b))
  sampled <- list(ratio=log2(bootstrap(upper)/bootstrap(lower)),
                  meanlog=bootstrap(logdiff)/total,probability=bootstrap(centered)/total)
  list(observed=observed,sampled=sampled,high=high,low=low)
}

# For baseline control fits only the untouched adult replicates
# enter the outcomes. In both fits keep all P12 pairs.
adult_index <- function(scope) {
  if (scope=="baseline_A") return(c(11L,12L,15L,16L))
  if (scope=="baseline_B") return(c(9L,10L,13L,14L))
  9:16
}
side_age_limits <- function(z,adult) {
  delta <- function(y) {
    i <- seq_len(ncol(y)%/%2L)
    rowMeans(y[,length(i)+i,drop=FALSE]-y[,i,drop=FALSE])
  }
  early <- delta(z[,1:8])
  late <- delta(z[,adult])
  stopifnot(all(is.finite(early+late)))
  limits <- function(x) as.numeric(quantile(x,c(.025,.975),type=7))
  a <- limits(early)
  b <- limits(late)
  c <- limits(late-early)
  data.table(early_chr_low=a[1],early_chr_high=a[2],adult_chr_low=b[1],
      adult_chr_high=b[2],interaction_chr_low=c[1],interaction_chr_high=c[2])
}
me3_panel <- function(mode,d) {
  if (mode=="plot") return(side_plot(d))
  y <- readRDS(file.path(side_root,paste0(mode,".rds")))
  stopifnot(identical(y$landmark,d$landmark))
  y
}
