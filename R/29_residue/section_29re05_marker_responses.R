# 29_residue/section_29re05_marker_responses.R
# How do H3K27me3 and reserved nuclear RNA respond in the two three-mark profiles?
# Unit    a weighted arm within a library, its difference from the opposite arm and the genotype contrast
# Inputs  29re04 pooled weights, 29re02 site outcomes and 29l5 chromatin and RNA panels
# Outputs 29_residue/tables/ effects, sample scores, rates and the impact of direct-count matching
# From research/R in mariner_env run
# Rscript 29_residue/section_29re05_marker_responses.R

library(data.table)
setDTthreads(1L)
source("29_residue/marker_outcomes.R")
out <- residue_root
x <- fread(file.path(out,"site_observations.tsv.gz"))
panel <- readout_panel(x$landmark)
draws <- chromosome_draws(x$chrom)
key <- c("cut","method")

# 29re05.1  Inspect pooled levels at the nominal threshold ----
# The labels higher and lower refer to H3K36me2. Do both
# arms gain H3K27me3 despite a negative difference? Compare
# the two condition means in addition to the difference.
weights <- fread(file.path(out,"residue_initial_weights.tsv.gz"))
primary <- weights[cut=="nominal" & method=="adjusted"]
stopifnot(identical(primary$landmark,x$landmark))
w <- as.matrix(primary[,..residue_arms])
y <- panel$map30_adult_meanlog$values
high <- colSums(y*w[,1])
low <- colSums(y*w[,2])
print(cbind(panel$map30_adult_meanlog$meta,high=high,low=low,difference=high-low))
print(reference_fit(high-low,panel$map30_adult_meanlog$meta)$row)

# 29re05.2  Refit each profile and apply the same chromosomes to every readout ----
# Averaging each arm's 144 assignments per site precedes
# calculating both arm levels. It does not average the reported
# effects across splits. The held RNA pairs are 3, 5, 6 and 7.
estimates <- list()
for (phase in periods) {
  prefix <- file.path(out,paste0("residue_",phase,"_"))
  assignments <- split(fread(paste0(prefix,"weights.tsv.gz")),by=key)
  effects <- samples <- frequencies <- list()
  for (label in names(assignments)) {
    a <- assignments[[label]]
    tag <- a[1L,..key]
    stopifnot(identical(a$landmark,x$landmark))
    weights <- as.matrix(a[,..residue_arms])
    measurements <- marker_responses(panel,weights,x$chrom,draws)
    result <- marker_estimates(measurements,tag)
    effects[[label]] <- result$effects
    samples[[label]] <- result$samples
    for (event in outcomes) {
      stamp <- cbind(tag,event=event)
      rate <- weighted_event(x,weights,x[[event]],stamp,draws)
      frequencies[[length(frequencies)+1L]] <- rate$results
    }
  }
  e <- rbindlist(effects)
  rates <- rbindlist(frequencies)
  estimates[[phase]] <- e
  print(e[cut=="nominal" & method=="adjusted" & scale=="meanlog",
           .(outcome,estimate,low,high,chr_low,chr_high)])
  print(rates[cut=="nominal" & method=="adjusted" & event %in% c("gain","loss","new_site"),
           .(event,high_fraction,low_fraction,diff,ratio,ratio_low,ratio_high)])
  write_precise(e,paste0(prefix,"effects.tsv"))
  write_precise(rbindlist(samples),paste0(prefix,"samples.tsv.gz"))
  write_precise(rates,paste0(prefix,"rates.tsv"))
}

# 29re05.3  Quantify the additional direct-count adjustment ----
# These extra covariates were present only in the optional ub
# specification. The unadjusted group must stay identical.
impact <- merge(estimates$initial,estimates$ub,by=c(key,"outcome","scale"),suffixes=c("_initial","_ub"))
impact[,shift:=estimate_ub-estimate_initial]
impact[,new_decision:=(low_initial>0)!=(low_ub>0) | (high_initial<0)!=(high_ub<0)]
stopifnot(all(impact[method=="raw",shift==0]))
print(impact[,.(n=.N,largest=max(abs(shift)),changed=sum(new_decision)),by=method])
write_precise(impact,file.path(out,"direct_impact.tsv"))
cat("Saved arm-specific estimates, event frequencies and sensitivity effects in",out,"\n")
