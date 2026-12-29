# Rscript verification/external/check_74_fixtures.R
# These two small original known-answer tests supplement the checks
# on the six actual assays. The source test used 1e-8 for a zero
# difference after matching. Preserve it in the fixture only.
source("74_tet_reads/position_sums.R")
source("74_tet_reads/matched_strata.R")
source("shared/precision.R")
draws <- rbind(observed=rep(1,19),pc_draws())
repeat_chr <- function(x) dplyr::bind_rows(lapply(chromosomes,function(chrom) data.frame(chrom,x)))
pair <- function(n,C,m,h) {
  colnames(n) <- colnames(C) <- pc_channels
  raw <- list(n=n,C=C)
  reference <- list(m=m,h=h)
  tracks <- list(P7=reference,WT=reference,TK=reference)
  state <- 4L*fraction_band(m+h)+fraction_band(m)
  # All reference pairs in the test have the same strand values
  # or no bearing on the known raw effect.
  ref <- list(strand=tracks,dyad=tracks,state=state,m=m,s=m+h)
  group_totals(list(group="example",window="gene",index=seq_len(nrow(n)/2)),direct_support(raw),ref)
}
n <- matrix(10L,6L,6L)
n[3,5:6] <- n[4,1:4] <- n[6, ] <- 0L
C <- matrix(rep(c(5,8,2,7,4,6),6L),6L,byrow=TRUE)
C[n==0] <- 0
known <- pair(n,C,rep(.4,6),rep(.3,6))$position
stopifnot(all(known$n==3))
tested <- list()
for (tag in known$support) {
  checked <- same_positions(repeat_chr(known[known$support==tag, ]),draws)
  expected <- switch(tag,dyad4_wt1=-20,dyad4_wt2=10,dyad4_pool=-5,dyad4_pool_depth2=-5,
                     c(vs_mean=-5,vs_WT1=-20,vs_WT2=10))
  if (length(expected)==1L) names(expected) <- "vs_comparator"
  for (key in names(expected)) {
    value <- checked$values[,paste(key,"h")]
    stopifnot(all(abs(value-expected[[key]])<1e-10))
    tested[[paste(tag,key)]] <- data.frame(test=tag,quantity=key,observed=value[1],
                                             expected=expected[[key]],draws=length(value)-1L)
  }
}
# A coverage distortion with identical per-strand biological rates.
# The TKO BS run has ten times the depth on the low-S strand.
n <- matrix(10L,40L,6L)
n[seq(1,40,2),2] <- 100L
m <- rep(c(.2,.6),20)
C <- round(n*m)
C[,c(2,4,6)] <- round(n[,c(2,4,6)]*(m+.2))
strata <- pair(n,C,m,rep(.2,40))$bins
records <- repeat_chr(strata)
comparisons <- comparison_groups()
fits <- lapply(c("none","density","p7"),function(policy) {
  matched_profiles(list(records),policy,draws,comparisons)$effects
})
out <- dplyr::bind_rows(fits)
stopifnot(nrow(out)>50L)
for (policy in c("none","p7")) {
  fit <- match_strata(stratum_channels(records),policy)
  for (adjust in c(FALSE,TRUE)) {
    value <- stratum_effect(fit,draws,adjust)$values[,"vs_mean h"]
    false_loss <- policy=="none" && !adjust
    if (false_loss) stopifnot(value[1]< -10) else stopifnot(all(abs(value)<1e-8))
    key <- paste(policy,if (adjust) "p7" else "none",sep="_")
    tested[[key]] <- data.frame(test="distorted BS depth",quantity=key,observed=value[1],
                      expected=if (false_loss) -100*.4*(10/11-.5) else 0,draws=length(value)-1L)
  }
}
results <- do.call(rbind,tested)
print(results)
stopifnot(max(abs(results$expected-results$observed))<1e-8)
write_precise(results,"verification/external/74_fixtures.tsv")
