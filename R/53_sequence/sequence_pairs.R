# 53_sequence/sequence_pairs.R
# Within a 500 bp window, compare CpGs with high and low orientation-
# averaged substrate preferences. Use different pools for the two sites.
source("53_sequence/window_groups.R")
forms <- c("T","U","M","H")
product_pairs <- c("TU","MU","HU","HM")
times <- list(P12=c(1,2),adult=c(3,4),normal=c(1,3),mut_age=c(2,4))
# For one side of the comparison take total modification T, unmodified
# U, methylated M and hydroxymethylated H as fractions. Untyped calls
# contribute to T and remain outside the named M and H components.
fractions <- function(y) {
  t <- y[,seq(1,80,5),drop=FALSE]
  values <- array(c(t,100-t,y[,seq(2,80,5)],y[,seq(3,80,5)])/100,c(nrow(y),16,4))
  stopifnot(min(values)>= -1e-9,max(values)<=1+1e-9)
  values
}
# Array axes are site, condition, independent pool set and chemical form.
# Without an age screen, separate sexes (00) or separate batches (batch).
lab_pair <- function(state,key,pools) {
  out <- array(NA_real_,c(nrow(state),4,2,4))
  if (key %in% c("00","batch")) {
    for (j in 1:4) for (k in 1:2) {
      within <- if (key=="00") (2*k-1L):(2*k) else c(k,k+2L)
      indices <- 4*(j-1L)+within
      out[,j,k, ] <- (state[,indices[1], ]+state[,indices[2], ])/2
    }
  } else {
    i <- match(key,age_screens)
    held <- age_roles(age_folds$early[i],age_folds$late[i],pools)$test
    for (j in 1:4) for (k in 1:2) out[,j,k, ] <- state[,held[j,k], ]
  }
  out
}
# Index by the exact word rather than ranking the measured CpGs.
# Residual A removes linear associations with six other measurements
# across the uniform 4,096-word dictionary, without using outcomes.
preference_pairs <- function(scores,code,shift) {
  x <- scores$profiles["primary", , ]
  selected <- c("A","B","TM","E1","D1")
  result <- lapply(selected,function(k) x[code+1L,k])
  names(result) <- selected
  result$shift_A <- x[shift+1L,"A"]
  result$shift_TM <- x[shift+1L,"TM"]
  nuisance <- x[,c("B","TM","TH","D1","gc","extra_cg")]
  residual <- x[,"A"]-as.vector(nuisance%*%qr.solve(nuisance,x[,"A"]))
  stopifnot(max(abs(crossprod(residual,nuisance)))<1e-8)
  scale <- sqrt(mean((residual-mean(residual))^2))
  result$A_resid <- residual[code+1L]/scale
  result$rescue_A <- scores$profiles["rescue",code+1L,"A"]
  lapply(result,unname)
}
# Restrict to windows containing both signs at the required magnitude.
# For each class keep the exact row indices and within-window divisor.
paired_windows <- function(value,window,cut=.5,available=rep(TRUE,length(window))) {
  good <- available & abs(value)>=cut
  if (cut==0) good <- good & value!=0
  high <- which(good & value>=cut)
  low <- which(good & value<= -cut)
  if (!length(high) || !length(low)) return(NULL)
  n <- max(window)
  hi <- tabulate(window[high],n)
  lo <- tabulate(window[low],n)
  keep <- which(hi>0L & lo>0L)
  if (!length(keep)) return(NULL)
  group <- function(ids) {
    i <- ids[hi[window[ids]]>0L & lo[window[ids]]>0L]
    list(i=i,window=window[i])
  }
  list(selected=keep,high=group(high),low=group(low),nh=hi[keep],nl=lo[keep])
}
# For each chemical pair AB keep end A × baseline B and baseline A × end B
# at a single site, separately for independent observations. These terms
# let the two-site test avoid estimating ratios where a call count is zero.
single_site_products <- function(z,pairs=product_pairs) {
  nf <- dim(z)[4]
  result <- array(0,c(nrow(z),2L,2L*(nf+length(pairs))))
  for (j in 1:nf) {
    result[, ,j] <- z[,1, ,j]
    result[, ,j+nf] <- z[,2, ,j]
  }
  for (k in seq_along(pairs)) {
    a <- match(substr(pairs[k],1,1),forms)
    b <- match(substr(pairs[k],2,2),forms)
    j <- 2L*(nf+k)-1L
    result[, ,j] <- z[,2, ,a]*z[,1, ,b]
    result[, ,j+1L] <- z[,1, ,a]*z[,2, ,b]
  }
  result
}
# Disjoint samples enter opposing sides of every cross-product. Swapping
# them and averaging gives the same weight to both assignments.
opposite_product <- function(x,y) (x[,1]*y[,2]+x[,2]*y[,1])/2
compare_pair_classes <- function(products,groups,pairs=product_pairs,nf=4L) {
  class_means <- function(rows,n) {
    v <- products[rows$i, , ,drop=FALSE]
    dim(v) <- c(length(rows$i),prod(dim(products)[2:3]))
    out <- rowsum(v,rows$window,reorder=FALSE)/n
    array(out,c(length(n),2L,dim(products)[3]))
  }
  hi <- class_means(groups$high,groups$nh)
  lo <- class_means(groups$low,groups$nl)
  at <- function(x,j) matrix(x[, ,j],ncol=2L)
  out <- list()
  for (j in seq_len(nf)) {
    h0 <- at(hi,j)
    h1 <- at(hi,j+nf)
    l0 <- at(lo,j)
    l1 <- at(lo,j+nf)
    out[paste0(forms[j],c("_h0","_h1","_l0","_l1"))] <- lapply(list(h0,h1,l0,l1),rowMeans)
    out[[paste0("factor_",forms[j],"_p")]] <- opposite_product(h1,l0)
    out[[paste0("factor_",forms[j],"_q")]] <- opposite_product(h0,l1)
  }
  for (k in seq_along(pairs)) {
    name <- pairs[k]
    j <- 2L*(nf+k)-1L
    out[[paste0("odds_",name,"_p")]] <- opposite_product(at(hi,j),at(lo,j+1L))
    out[[paste0("odds_",name,"_q")]] <- opposite_product(at(hi,j+1L),at(lo,j))
    for (label in c("base","end")) {
      offset <- if (label=="end") nf else 0L
      a <- offset+match(substr(name,1,1),forms)
      b <- offset+match(substr(name,2,2),forms)
      out[[paste(label,name,"p",sep="_")]] <- opposite_product(at(hi,a),at(lo,b))
      out[[paste(label,name,"q",sep="_")]] <- opposite_product(at(hi,b),at(lo,a))
    }
  }
  do.call(cbind,out)
}
# One vote per window after averaging over its high × low CpG pairs.
# The pair count is recorded for interpretation but is not a regression weight.
sum_pair_groups <- function(chr,metadata,sets,groups,y) {
  stopifnot(nrow(y)==length(groups$selected),all(is.finite(y)))
  result <- list()
  for (label in names(sets)) {
    mask <- sets[[label]]
    i <- which(mask[groups$selected])
    if (!length(i)) next
    n1 <- groups$nh[i]
    n2 <- groups$nl[i]
    result[[label]] <- data.frame(chrom=chr,group=label,available=sum(mask),windows=length(i),
      high=sum(n1),low=sum(n2),pairs=sum(n1*n2),metadata,as.list(colSums(y[i, ,drop=FALSE])))
  }
  dplyr::bind_rows(result)
}
pair_populations <- function(location,chr,key) {
  split <- if (key=="batch") "00" else key
  groups <- group_table(location$masks)
  select <- which(groups$split==split)
  sets <- setNames(location$masks[select],groups$group[select])
  if (split=="00") {
    alternative <- readRDS(file.path("53_sequence/populations",paste0(chr,".rds")))$full_end
    sets$P20_low_restored <- alternative$P20_low00
    sets$P20_high_restored <- alternative$P20_high00
  }
  sets
}
