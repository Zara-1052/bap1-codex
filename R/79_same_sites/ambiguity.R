# 79_same_sites/ambiguity.R
# Each field is a linear function of counts after their classification.
# Limits are conditional on membership and on the observed call totals.
call_scores <- list(T=c(1,1,0),M=c(1,0,0),H=c(0,1,0),M_minus_halfT=c(.5,-.5,0))
# x has one row per *nonzero* oriented strand influence, with columns
# sample, panel_index, strand, word, coefficient, M, H, T, C, total.
classification_range <- function(x,field,include_extra) {
  score <- call_scores[[field]]
  U <- x$T-x$M-x$H
  E <- x$total-x$T-x$C
  n <- x$T+x$C
  stopifnot(min(U)>=0,min(E)>=0,min(n)>0)
  original <- switch(field,T=x$T,M=x$M,H=x$H,M_minus_halfT=x$M-.5*x$T)
  observed <- sum(100*x$coefficient*original/n)
  weight <- 100*x$coefficient/if (include_extra) x$total else n
  # An untyped *modified* call can be M or H. In the extended
  # calculation an unclassified observation may also be C.
  extra <- if (include_extra) E else 0
  low <- U*min(score[1:2])+extra*min(score)
  high <- U*max(score[1:2])+extra*max(score)
  known <- score[1]*x$M+score[2]*x$H+score[3]*x$C
  center <- sum(weight*(known+(low+high)/2))
  radius <- sum(abs(weight)*(high-low)/2)

  # An alternative requires the same assignment for every occurrence
  # of a given oriented 8-mer. Pool signed contributions separately by
  # ambiguity type before finding the worst case.
  change <- cbind(untyped=weight*U*diff(range(score[1:2]))/2,
                  extra=weight*extra*diff(range(score))/2)
  by_word <- rowsum(change,x$word,reorder=FALSE)
  constrained <- sum(abs(by_word))
  stopifnot(constrained<=radius+1e-8)
  data.frame(measured=observed,lo=center-radius,hi=center+radius,
       motif_lo=center-constrained,motif_hi=center+constrained,
       callable=sum(n),untyped=sum(U),extra=sum(E))
}
