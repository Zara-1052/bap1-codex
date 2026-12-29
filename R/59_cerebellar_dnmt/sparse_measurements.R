# 59_cerebellar_dnmt/sparse_measurements.R
# A site contributes once per measured dyad. Two singly observed
# dyads do not imply that both strands were measured on either one.
source("59_cerebellar_dnmt/cerebellar_profiles.R")
dnmt_products <- "59_cerebellar_dnmt/products"
read_products_dnmt <- function(chr) readRDS(file.path(dnmt_products,paste0(chr,".rds")))
paired_rules <- c("paired","unit_pair")
adjusted_rules <- c("He","He_single","WT8ref")
joint_rules <- c("same_strand","same_window")
dnmt_count_fields <- c("dyads","windows","plus","minus","both","m","n","unit","pair_unit")
dnmt_responses <- c("T","by_window","placed_T","reference_gap","gap","imbalance")
dnmt_classes <- c("aligned","opposed")
oriented_fields <- c("count","high_n","low_n","high_mod","low_mod","high_gt","low_gt","tie",
                       "high_rate_sum","low_rate_sum","gap_sum","reference_gap_sum","imbalance_sum")
dnmt_pairs <- data.frame(control=c(1L,1L,2L,2L),deletion=c(3L,4L,3L,4L))
pair_name <- function(a,b) paste0(dnmt_names[b],"_vs_",dnmt_names[a])
strand_percent <- function(z) {
  p <- 100*z[,,,"m"]/z[,,,"n"]
  stopifnot(all(is.finite(p)==(z[,,,"n"]>0)))
  p
}
# He requires both measured strands in both animals. Each animal
# contributes one value per strand, independent of the depth.
normal_he <- function(calls) {
  y <- strand_percent(calls)
  (y[,1,]+y[,2,])/2
}
# A singly observed side is centered on the external dyad mean.
# bias=1 is plus only and -1 is minus only. The reference gap is the
# measured difference on that normal dyad before our coverage mask.
sparse_dyads <- function(mode,selection,d,rates,depth,x,reference=NULL,modified=NULL) {
  i <- which(selection)
  n <- depth[i,,drop=FALSE]
  present <- n>0
  plus <- present[,1]
  minus <- present[,2]
  both <- plus & minus
  stopifnot(all(plus | minus))
  measured <- rates[i,,drop=FALSE]
  measured[!present] <- 0
  baseline <- reference_gap <- placed <- numeric(length(i))
  if (!is.null(reference)) {
    ref <- reference[i,,drop=FALSE]
    stopifnot(all(is.finite(ref)))
    baseline <- rowMeans(ref)
    reference_gap <- ref[,1]-ref[,2]
    ref[!present] <- 0
    placed <- rowSums(ref)/(1+both)
  }
  total <- rowSums(measured)/(1+both)
  bias <- as.integer(plus)-as.integer(minus)
  gap <- 2*(measured[,1]-measured[,2]-bias*baseline)/(1+both)
  if (mode=="observed") gap[] <- 0 else
    stopifnot(all(abs(gap[both]-measured[both,1]+measured[both,2])<1e-10))
  y <- cbind(T=total,by_window=numeric(length(i)),placed_T=placed,reference_gap,gap,imbalance=bias)
  m <- if (is.null(modified)) numeric(length(i)) else rowSums(modified[i,,drop=FALSE])
  counts <- cbind(dyads=rep(1L,length(i)),windows=rep(0L,length(i)),plus,minus,both,m,n=rowSums(n),
         unit=rowSums(n)==1L,pair_unit=n[,1]==1L & n[,2]==1L)
  stopifnot(identical(colnames(counts),dnmt_count_fields),identical(colnames(y),dnmt_responses),all(is.finite(y)))
  list(site=i,pos=d$pos[i],tags=d$tags[i,,drop=FALSE],x=x[i,,drop=FALSE],y=y,
       observed=present,counts=counts,measured=measured)
}
# Distinguish a missing side, a covered side with one call, and a
# paired CpG. Normal WT at eight weeks supplies only the paired fits.
individual_modes <- function(j,n,p,he) {
  covered <- rowSums(n[,j,]>0)>0
  both <- rowSums(n[,j,]>0)==2L
  one_each <- n[,j,1]==1L & n[,j,2]==1L
  masks <- list()
  if (j<=4L) {
    external <- rowSums(is.finite(he))==2L
    masks <- list(observed=covered,He=covered & external,
             He_single=rowSums(n[,j,])==1L & external,WT8ref=covered & rowSums(is.finite(p[,5,]))==2L)
  }
  c(masks,list(paired=both,unit_pair=one_each))
}
# Return the first representative coordinate and an unweighted mean
# per covered 500 bp window, after averaging sides within each dyad.
per_window <- function(pos,values) {
  window <- pos%/%500L
  if (!length(pos)) return(list(index=integer(),value=numeric()))
  first <- which(!duplicated(window))
  n <- diff(c(first,length(pos)+1L))
  total <- as.numeric(rowsum(matrix(values,ncol=1),window,reorder=FALSE))
  list(index=first,value=total/n)
}
# Different measured dyads can occupy the same window in two mice.
# Require their control labels to be the same before subtracting.
common_windows <- function(d,rates,depth,a,b) {
  one <- function(j) {
    i <- which(rowSums(depth[,j,]>0)>0)
    p <- rowMeans(rates[i,j,],na.rm=TRUE)
    w <- per_window(d$pos[i],p)
    data.frame(site=i[w$index],window=d$pos[i[w$index]]%/%500L,value=w$value)
  }
  u <- one(a)
  v <- one(b)
  both <- dplyr::inner_join(u,v,by="window",relationship="one-to-one",suffix=c("_control","_deletion"))
  i <- both$site_control
  stopifnot(all(d$tags[i,]==d$tags[both$site_deletion,]))
  list(site=i,other=both$site_deletion,pos=d$pos[i],tags=d$tags[i,,drop=FALSE],
       gap=both$value_deletion-both$value_control)
}
