# 97_chromatin_discussion/regional_changes.R
# H and L refer first to H3K36me2, then to mutant-minus-control
# H2AK119ub change. Keep each endpoint's missing cells out of both
# the weighted numerator and its matching denominator.
source("shared/quantile_bins.R")
region_arm <- function(k,u,n_groups) {
  extreme <- function(x) ifelse(x==n_groups,"H",ifelse(x==1,"L",NA_character_))
  ifelse(k %in% c(1,n_groups) & u %in% c(1,n_groups),paste0(extreme(k),extreme(u)),NA_character_)
}

# Each draw is a vector of 19 chromosome multiplicities. The first
# row uses each chromosome once for the observed value. The other
# rows are the fixed 34v or 34x chromosome bootstrap draws.
regional_interaction <- function(d,value,draws,weight=rep(1,nrow(d))) {
  stopifnot(nrow(d)==length(value),length(weight)==nrow(d),all(weight>=0),
            ncol(draws)==19L,all(draws[1,]==1),all(rowSums(draws)==19L))
  chrom <- as.integer(sub("^chr","",d$chrom))
  estimate <- function(side) {
    use <- which(d$arm==side & is.finite(value))
    sums <- function(x) {
      by_chr <- rowsum(x[use],chrom[use])
      total <- numeric(19)
      total[as.integer(rownames(by_chr))] <- by_chr[,1]
      as.vector(draws %*% total)
    }
    mass <- sums(weight)
    sums(weight*value)/ifelse(mass>0,mass,NA_real_)
  }
  hh <- estimate("HH")
  hl <- estimate("HL")
  lh <- estimate("LH")
  ll <- estimate("LL")
  effect <- (hh-hl)-(lh-ll)
  usable <- effect[-1]
  usable <- usable[is.finite(usable)]
  limits <- quantile(usable,c(.025,.975),names=FALSE)
  data.frame(HH=hh[1],HL=hl[1],LH=lh[1],LL=ll[1],
          U_shift_high_K=hh[1]-hl[1],U_shift_low_K=lh[1]-ll[1],
          difference=effect[1],chrom_low=limits[1],chrom_high=limits[2],draws=length(usable))
}

