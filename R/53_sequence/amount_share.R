# 53_sequence/amount_share.R
# Decompose the 5hmCG slope into the contribution expected from the
# local amount of modified CG and the remaining association.
source("53_sequence/within_window.R")
source("53_sequence/public_measurements.R")
chemical_features <- c(model_terms$common,"E1")
profile_groups <- c("stable","loss","gain","gain_both","gain_neither","loss_ac_loss",
                     "gain_ac_loss","loss_ac","gain_ac","loss_both")
profile_details <- c("T","H","zero_T","H_despite_zero","H_over_T","any_zero_T","any_H_over_T",
                     "T1","H1","T2","H2")
components <- c("T","H","amount","remainder","cross_T","cross_H","cross_amount","cross_remainder")
individual_terms <- c("sample1_T","sample1_H","sample2_T","sample2_H")
# Use row-major upper-triangle order to store the 28 distinct terms.
p <- length(chemical_features)
upper <- do.call(rbind,lapply(seq_len(p),function(i) cbind(i,i:p)))

# Membership uses earlier control pools separately for every screen.
# The distance criterion concerns the nearest site of four types.
composition_groups <- function(chr,q,annotation,split,pools) {
  grid <- q$windows
  stopifnot(all(grid$start==annotation$start),all(annotation$chrom==chr))
  far <- annotation$any_tss>2000L
  distal <- far & annotation$island>2000L & annotation$island_unmasked>2000L
  active <- q$masks$P20_high00
  restored <- q$full_end$P20_high00
  i <- match(split,age_screens)
  roles <- age_roles(age_folds$early[i],age_folds$late[i],pools)
  adult <- rowMeans(grid[paste0("total",roles$screen[3:4]-1L)])
  stopifnot(all(adult>=0 & adult<=100))
  band <- pmin(90,adult%/%10*10)
  groups <- setNames(q$masks[paste0(profile_groups,split)],profile_groups)
  additional <- list()
  for (name in c("stable","loss","gain")) {
    member <- groups[[name]]
    subsets <- list(far=far,distal=distal,P20=active,P20_far=active & far,atac_loss=q$masks$atac_loss00)
    for (label in names(subsets)) groups[[paste(name,label,sep="_")]] <- member & subsets[[label]]
    for (cut in seq(0,90,10)) groups[[paste0(name,"_C",cut)]] <- member & band==cut
    additional[[paste0(name,"_P20_restored")]] <- member & restored
    additional[[paste0(name,"_P20_far_restored")]] <- member & restored & far
  }
  list(groups=c(groups,additional),held=roles$test)
}
# One window carries unit weight, divided uniformly over observations.
# Return the centered design and its upper-triangle moments by window.
composition_design <- function(scores,window) {
  n <- rle(window)$lengths
  stopifnot(ncol(scores)==p,min(n)>=2L,!is.unsorted(window))
  id <- rep(seq_along(n),n)
  centered <- scores-(rowsum(scores,id,reorder=FALSE)/n)[id, ]
  w <- centered/n[id]
  xx <- vapply(seq_len(nrow(upper)),function(j) {
    as.vector(rowsum(w[,upper[j,1]]*centered[,upper[j,2]],id,reorder=FALSE))
  },numeric(length(n)))
  list(n=n,id=id,weight=w,xx=xx,window=window[!duplicated(window)])
}
# The four input columns are total and 5hmCG in two distinct samples.
# Start with H = share × T + residual within each window. At zero T
# the amount term is zero, even when the separate TAB assay sees H.
composition_moments <- function(pair,design) {
  id <- design$id
  avg <- rowsum(pair,id,reorder=FALSE)/design$n
  ta <- avg[,1]
  ha <- avg[,2]
  tb <- avg[,3]
  hb <- avg[,4]
  t <- (ta+tb)/2
  h <- (ha+hb)/2
  share <- ifelse(t>0,h/t,0)
  v <- lapply(1:4,function(j) rowsum(design$weight*pair[,j],id,reorder=FALSE))
  at <- v[[1]]
  ah <- v[[2]]
  bt <- v[[3]]
  bh <- v[[4]]
  amount <- (at+bt)*share/2
  observed <- (ah+bh)/2
  # Use the other sample for local opportunity, so the site term
  # and its multiplier do not reuse the same observations.
  cross_t <- (at*tb+bt*ta)/2
  cross_h <- (ah*tb+bh*ta)/2
  cross_amount <- (at*hb+bt*ha)/2
  scores <- list((at+bt)/2,observed,amount,observed-amount,cross_t,cross_h,cross_amount,cross_h-cross_amount)
  details <- cbind(t,h,t==0,t==0 & h!=0,h>t,ta==0 | tb==0,ha>ta | hb>tb,ta,ha,tb,hb)
  colnames(details) <- profile_details
  pack <- function(terms) {
    # Interleave component columns within each feature.
    z <- do.call(cbind,terms)
    order <- as.vector(t(matrix(seq_len(ncol(z)),nrow=p)))
    z[,order]
  }
  result <- cbind(details,design$xx,design$xx*t,pack(scores),pack(v))
  stopifnot(ncol(result)==151L,all(is.finite(result)))
  result
}
