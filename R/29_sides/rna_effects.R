# 29_sides/rna_effects.R
# RNA contrasts use fourteen paired adult libraries. The held set
# excludes the three pairs used in the earlier RNA adjustment.
source("29_sides/shared_contrasts.R")
rna_sets <- list(all=1:14,held=c(rna_held,rna_held+7L))
rna_table <- function(key,values) {
  results <- list()
  for (subset in names(rna_sets)) {
    j <- rna_sets[[subset]]
    effect <- library_effect(values$point[j],values$sampled[,j])
    shift <- function(x) {
      if (key$measure=="ratio") x <- log2(x)
      n <- length(j)%/%2L
      mean(x[j[n+seq_len(n)]]-x[j[seq_len(n)]])
    }
    high <- shift(values$upper)
    low <- shift(values$lower)
    stopifnot(abs(effect$estimate-(high-low))<1e-8)
    results[[subset]] <- cbind(key,libraries=subset,effect,upper_change=high,lower_change=low)
  }
  samples <- cbind(key,data.table(library=rna_names,upper=values$upper,
                              lower=values$lower,contrast=values$point))
  list(samples=samples,effects=rbindlist(results))
}

# A tied flank contributes one half to either orientation in the
# fraction analysis. Summing the signed contributions yields twice
# the probability of exceeding the opposite flank, minus one.
paired_rna <- function(left,right,w,boot,measure) {
  if (measure=="fraction") {
    sign <- .5*sign(left-right)
    left <- .5+sign
    right <- .5-sign
  }
  if (measure %in% c("meanlog","pseudocount1")) {
    pseudo <- if (measure=="meanlog") .25 else 1
    left <- log2(left+pseudo)
    right <- log2(right+pseudo)
  }
  arms <- oriented_pair(w,left,right)
  high <- colSums(arms$upper)
  low <- colSums(arms$lower)
  if (measure=="ratio") {
    observed <- log2(high/low)
    samples <- log2(boot(arms$upper)/boot(arms$lower))
  } else {
    observed <- high-low
    samples <- boot(arms$upper-arms$lower)/as.vector(boot(rowSums(w)))
  }
  list(point=observed,sampled=samples,upper=high,lower=low)
}
