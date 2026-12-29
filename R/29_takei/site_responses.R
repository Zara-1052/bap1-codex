# 29_takei/site_responses.R
# Compare relative H3K27me3 contrasts at P12 and adult. The early
# and adult studies use different animals. The same image grouping
# is applied to both ages and every library before any contrast.
source("29_takei/site_profiles.R")

# Use all four P12 pairs. For control-matched sensitivities restrict
# adult outcomes to pairs that did not enter the match.
response_estimate <- function(values,simulated,policy="complete") {
  adult <- adult_index(policy)
  effect <- age_effect(values[1:8],values[adult])
  limits <- side_age_limits(simulated,adult)
  cbind(effect,limits)
}

# Assign unit total mass separately to the upper and lower regions.
# A sampled chromosome changes both denominators. Preserve the raw
# arithmetic means even for analyses of log-transformed measurements.
site_response <- function(y,w,chrom,method="ratio",policy="complete",boot=resample_sides(chrom)) {
  stopifnot(ncol(y)==16L,nrow(w)==nrow(y),length(chrom)==nrow(y),min(y)>=0)
  observed <- between_contrast(y,w,boot,measure=method,pseudo=.25)
  levels <- crossprod(w,y)
  if (method=="ratio") stopifnot(max(abs(log2(levels[1L,]/levels[2L,])-observed$point))<1e-9)
  used <- seq_len(ncol(y)) %in% c(1:8,adult_index(policy))
  samples <- data.table(sample=colnames(y),used=used,early=seq_len(16L)<=8L,
             ctrl=rep(c(TRUE,FALSE),each=4L,times=2L),high=levels[1L,],
             low=levels[2L,],summary=observed$point)
  result <- response_estimate(observed$point,observed$sampled,policy)
  list(effects=result,samples=samples,observed=observed$point,boot=observed$sampled)
}
