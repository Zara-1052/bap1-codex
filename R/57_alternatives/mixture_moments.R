# 57_alternatives/mixture_moments.R
# A fixed odds ratio within hidden states can give different marginal
# odds after mixing. The estimated covariance applies to modification
# probabilities across those states. EM-seq supplies strand marginals.
source("57_alternatives/pool_assignments.R")

# Let D be the plus-minus gap, P the probability of a plus-only
# modified draw and Q of a minus-only draw, for independent reads.
# The statistic K = -D_control * (P_mutant Q_control - Q_mutant P_control)
# is bounded above by D_control² times the mutant state covariance.
# Estimate products with no repeated read in a square.
mixture_moments <- function(control,mutant,squared=NULL,independent=NULL) {
  C <- control[,1]
  U <- control[,2]
  F <- mutant[,1]
  V <- mutant[,2]
  dc <- C-U
  dm <- F-V
  pm <- F*(1-V)
  qm <- V*(1-F)
  if (is.null(independent)) {
    # Use the factorial second moments wherever C² or U² occurs.
    C2 <- squared[,1]
    U2 <- squared[,2]
    d2 <- C2+U2-2*C*U
    dP <- C2*(1-U)-C*(U-U2)
    dQ <- U*(C-C2)-U2*(1-C)
    dU <- C*U-U2
    leading <- dc
  } else {
    # An alternative uses another control as the first factor. It
    # requires the orientation to transfer between the two sexes.
    leading <- independent[,1]-independent[,2]
    d2 <- leading*dc
    dP <- leading*C*(1-U)
    dQ <- leading*U*(1-C)
    dU <- leading*U
  }
  stopifnot(max(abs(dP-dQ-d2))<1e-12)
  K <- qm*dP-pm*dQ
  # A second, more restrictive model adds fully modified and
  # unmodified states to a control-like profile, one mixture per CpG.
  unchanged <- leading*dm
  fully_modified <- V*d2-dm*dU
  unmodified <- d2-unchanged-fully_modified
  cbind(d2,K,B=(pm+qm)*d2/2,unchanged,fully_modified,unmodified)
}
summarize_mixture <- function(chrom,values) {
  totals <- em_sums(cbind(n=1,values),chrom)
  scale <- totals[,"d2"]
  stopifnot(min(scale,totals[,"B"])>0)
  three <- totals[,c("unchanged","fully_modified","unmodified")]/scale
  stopifnot(max(abs(rowSums(three)-1))<1e-9)
  cbind(mean_D2_pp2=1e4*scale/totals[,"n"],mean_K_pp4=1e8*totals[,"K"]/totals[,"n"],
        covariance_floor_pp2=1e4*totals[,"K"]/scale,fraction_floor=totals[,"K"]/totals[,"B"],three)
}
