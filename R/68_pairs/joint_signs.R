# 68_pairs/joint_signs.R
# Compare H per call and H per modified call. Cross-multiplication
# preserves exact ties in the integer counts. The denominator filter
# is applied after measuring the strength of the sequence preference.
source("68_pairs/direct_pairs.R")
sign_codes <- c("lower","equal","higher")
sample_pairs <- rbind(CBM2=c(1,1),CBM3=c(2,2),HCBM2_SCBM3=c(1,2),HCBM3_SCBM2=c(2,1))
observed_signs <- function(raw,idx,score) {
  counts <- mouse_counts(raw[idx,,,,drop=FALSE])
  # Read the preferred side of both mice, then their opposite sides.
  # Promote to doubles before cross-products and check exact range.
  reversed <- score[idx]<0
  orient <- function(s) {
    a <- counts[,,s,]
    a[reversed,,] <- counts[reversed,,3-s,,drop=FALSE]
    storage.mode(a) <- "double"
    a
  }
  high <- orient(1)
  low <- orient(2)
  h1 <- high[,,"H"]
  h0 <- low[,,"H"]
  t1 <- h1+high[,,"M"]
  t0 <- h0+low[,,"M"]
  v1 <- t1+high[,,"C"]
  v0 <- t0+low[,,"C"]
  stopifnot(min(v1,v0)>=10,max(v1,v0)^2<2^53)
  h <- sign(h1*v0-h0*v1)
  share <- sign(h1*t0-h0*t1)
  total <- sign(t1*v0-t0*v1)
  stopifnot(all(total[h<0 & share>0]<0),all(total[h>0 & share<0]>0))
  list(n=pmin(t1[,1],t1[,2],t0[,1],t0[,2]),h=h,share=share,total=total)
}
# A cross-mouse cell compares the first mouse's H sign to the
# second's share sign. Requiring both signs in both mice is stricter.
joint_table <- function(h,share) {
  counts <- list()
  for (label in rownames(sample_pairs)) {
    q <- h[,sample_pairs[label,1]]
    r <- share[,sample_pairs[label,2]]
    cells <- tabulate(3L*(q+1L)+(r+1L)+1L,nbins=9L)
    stopifnot(sum(cells)==nrow(h))
    names(cells) <- paste(label,"H",rep(sign_codes,each=3),"S",rep(sign_codes,3),sep="_")
    margins <- setNames(c(sum(q<0),sum(r>0)),paste0(label,c("_H_lower","_S_higher")))
    counts[[label]] <- c(cells,margins)
  }
  c(do.call(c,unname(counts)),
    both_H_lower_S_higher=sum(rowSums(h<0 & share>0)==2),
    both_H_higher_S_lower=sum(rowSums(h>0 & share<0)==2),
    both_H_lower=sum(rowSums(h<0)==2),both_S_higher=sum(rowSums(share>0)==2))
}
