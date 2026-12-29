# 61_state_mixture/section_61aj_recovery.R
# What range of site-specific recovery could reverse the earlier-state prediction?
# Unit    One ratio with shared per-element multipliers across states and genotypes.
# Inputs  61a sites, 61b counts, 61d normal signals and 61ah selected groups.
# Outputs 61_state_mixture/tables/recovery_extremes.tsv and recovery_calibrated.tsv.
# From research/R in mariner_env run   Rscript 61_state_mixture/section_61aj_recovery.R

source("shared/precision.R")
source("61_state_mixture/states.R")
source("61_state_mixture/site_panels.R")
source("61_state_mixture/library_effects.R")
source("61_state_mixture/entropy_balance.R")
source("61_state_mixture/opposite_groups.R")
source("61_state_mixture/recovery_limits.R")
out <- "61_state_mixture/tables"
elements <- readRDS(file.path(out,"elements.rds"))
panels <- readRDS(file.path(out,"panels.rds"))
actual <- subset(read.delim(file.path(out,"opposite.tsv")),mode=="main" & assay=="end" & !distal & !disjoint)
anchor <- elements$clear & elements$away
signal <- relative_signal(bulk_counts(),anchor)
controls <- control_means(signal)
data.table::setDTthreads(1L)

# 1. Find the most favorable location-specific multipliers separately
# for the two groups. This requires their memberships to be disjoint.
extremes <- calibrated <- list()
for (sex in series) {
  reference <- readRDS(file.path(out,paste0("profiles_",sex,".rds")))[,state_names]
  normal <- relative_signal(reference,anchor)
  pooled <- colSums(reference[anchor,other_states])
  other <- as.numeric(normal[,other_states]%*%(pooled/sum(pooled)))
  for (code in screens) {
    groups <- opposing_groups(panels,"main",code)
    i <- groups$LB
    j <- groups$GA
    stopifnot(!length(intersect(i,j)))
    ratio <- log2(colMeans(signal[i,])/colMeans(signal[j,]))
    fit <- library_effect(ratio)
    stopifnot(abs(fit$effect-actual$effect[actual$split==code])<1e-10)
    for (donor in early_states) {
      a <- recovery_cutoff(normal[i,donor],normal[i,"P63mat"],TRUE)
      b <- recovery_cutoff(normal[j,donor],normal[j,"P63mat"],FALSE)
      for (fraction in c(1,.2,.1)) {
        row <- data.frame(ref=sex,split=code,donor=donor,exchange=fraction,
          observed=fit$effect,lo=fit$lo,reverse=recovery_threshold(a,b,fraction,0),
          reach_low=recovery_threshold(a,b,fraction,fit$lo),
          reach_point=recovery_threshold(a,b,fraction,fit$effect))
        for (factor in c(1,2,4,8,16)) {
          effect <- recovery_upper(a,b,factor,fraction)
          row[[paste0("effect",factor)]] <- effect$value
          row[[paste0("n_high_a",factor)]] <- effect$n_a
          row[[paste0("n_high_b",factor)]] <- effect$n_b
        }
        extremes[[length(extremes)+1L]] <- row
      }
    }

    # 2. In a second comparison, estimate one multiplier at each site
    # from controls in one collection. Re-normalize each state on the
    # distant denominator and compare to the other collection.
    for (train in names(pool_rows)) {
      test <- setdiff(names(pool_rows),train)
      observed <- single_collection(ratio,test)
      for (prior in c(.25,1)) for (share in c(1,.9,.7)) {
        template <- share*normal[,"P63mat"]+(1-share)*other
        h <- (controls[[train]]+prior)/(template+prior)
        adjusted <- relative_signal(normal[,granule_states]*h,anchor)
        a <- colMeans(adjusted[i,])
        b <- colMeans(adjusted[j,])
        x <- a/a[1]
        y <- b/b[1]
        calibrated[[length(calibrated)+1L]] <- data.frame(ref=sex,split=code,train=train,test=test,
          offset=prior,adult_share=share,donor=granule_states,a_vs_adult=x,b_vs_adult=y,
          predicted=log2(x/y),opposed=x<1 & y>1,observed=observed$effect,lo=observed$lo,hi=observed$hi,
          h_a_p05=unname(quantile(h[i],.05)),h_a_p95=unname(quantile(h[i],.95)),
          h_b_p05=unname(quantile(h[j],.05)),h_b_p95=unname(quantile(h[j],.95)),row.names=NULL)
      }
    }
  }
}
extremes <- do.call(rbind,extremes)
calibrated <- do.call(rbind,calibrated)
print(aggregate(cbind(reverse,reach_low,reach_point)~ref+exchange,subset(extremes,split=="11"),min))
print(with(subset(calibrated,donor!="P63mat"),table(ref,split,opposed)))
write_precise(extremes,file.path(out,"recovery_extremes.tsv"))
write_precise(calibrated,file.path(out,"recovery_calibrated.tsv"))
cat(sum(!is.finite(extremes$reach_point)),"targets not attained in the search range. Saved to",out,"\n")
