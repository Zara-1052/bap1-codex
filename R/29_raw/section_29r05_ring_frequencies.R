# 29_raw/section_29r05_ring_frequencies.R
# Do more acquired sites respond, or do a few sites carry most of the signal?
# Unit    a RING1B event at a summit, plus the contribution of each acquired summit
# Inputs  29r04 classified sites and normalized MAPQ 30 library counts
# Outputs 29_raw/tables/ rate estimates, initial and corrected intervals, distributions and influence
# From research/R in mariner_env run
# Rscript 29_raw/section_29r05_ring_frequencies.R

library(data.table)
setDTthreads(1L)
source("29_raw/summit_fragments.R")
out <- raw_root
data <- readRDS(file.path(out,"ring_signals.rds"))
d <- data$sites
np <- reticulate::import("numpy",convert=FALSE)
events <- c("ring_touched","ring_gain","ring_loss","window_ring_gain","window_ring_loss",
   "map30_plus","map30_minus","map30_earlier_gain","map30_both_positive","map30_both_negative",
   "map30_all_positive","map30_all_negative","map30_both_strict","unique_plus","unique_all_positive",
   "unique_both_strict","short_plus","mono_plus","long_plus")
labels <- list(primary=d$relative_new,external_threshold=d$cross,top5=d$me3_d>=quantile(d$me3_d,.95),
               joint=d$early==3L & d$k36==1L)

# 29r05.1  Compare call rates with raw evidence ----
# First compare acquired summits with the remaining population.
# The denominator also includes summits without a reported call.
# Next restrict to tested summits, or remove chromosome 9.
print(table(acquired=d$relative_new,called=d$ring_gain,repeated=d$map30_both_strict))
comparisons <- list()
for (name in names(labels)) {
  comparisons[[name]] <- rbindlist(lapply(events,function(k)
    event_comparison(d$chrom,labels[[name]],d[[k]],k,name)))
}
for (name in c("touched_only","without_chr9")) {
  if (name=="touched_only") {
    x <- d[ring_touched==TRUE]
    fields <- c("ring_gain","ring_loss")
  } else {
    x <- d[chrom!="chr9"]
    fields <- c("ring_gain","map30_plus","map30_both_strict")
  }
  comparisons[[name]] <- rbindlist(lapply(fields,function(k)
    event_comparison(x$chrom,x$relative_new,x[[k]],k,name)))
}

# 29r05.2  Preserve the correction for zero-event groups ----
# With an event absent in every observed chromosome of an arm,
# chromosome resampling cannot create it. A degenerate interval
# conveys false precision. Keep the observed rates and ratio.
initial <- rbindlist(comparisons)
rates <- copy(initial)
zero <- rates$events_case==0L | rates$events_other==0L
rates[zero,c("rr_lo","rr_hi"):=list(NA_real_,NA_real_)]
changes <- initial[zero,.(subset,endpoint,events_case,events_other,rr,
                            initial_low=rr_lo,initial_high=rr_hi)]
changes[,c("revised_low","revised_high"):=list(rates$rr_lo[zero],rates$rr_hi[zero])]
print(changes)
print(rates[subset=="primary",.(endpoint,events_case,n_case,events_other,n_other,rr,rr_lo,rr_hi)])
write_precise(initial,file.path(out,"ring_rates_pre_zero_fix.tsv"))
write_precise(changes,file.path(out,"ring_zero_events.tsv"))
write_precise(rates,file.path(out,"ring_rates.tsv"))

# 29r05.3  Inspect the spread before attributing the mean to every site ----
# The three plotted track summaries were stored in single precision.
# Reproduce their accumulation and percentile interpolation. The
# fragment summaries retain the full count-derived precision.
five_points <- function(values,single) {
  p <- c(.10,.25,.5,.75,.9)
  if (!single) return(quantile(values,p,names=FALSE))
  y <- sort(values)
  position <- (length(y)-1L)*(100*p/100)
  w <- position-floor(position)
  a <- y[floor(position)+1L]
  b <- y[ceiling(position)+1L]
  delta <- float32(b-a)
  ifelse(w>=.5,b-(1-w)*delta,a+w*delta)
}
features <- c("ring_c","ring_m","ring_d","map30_C","map30_M","map30_LFC","unique_LFC","short_LFC",
              "mono_LFC","long_LFC")
distribution <- list()
for (feature in features) {
  for (group in c("new","rest")) {
    v <- d[[feature]][d$relative_new==(group=="new")]
    single <- startsWith(feature,"ring_")
    average <- mean(v)
    if (single) {
      total <- reticulate::py_to_r(np$sum(np$array(v,dtype="float32")))
      average <- float32(as.numeric(total)/length(v))
    }
    q <- five_points(v,single)
    distribution[[length(distribution)+1L]] <- data.table(measure=feature,group,n=length(v),mean=average,
                    q10=q[1],q25=q[2],median=q[3],q75=q[4],q90=q[5])
  }
}
write_precise(rbindlist(distribution),file.path(out,"ring_distribution.tsv"))

# 29r05.4  Remove one acquired summit at a time ----
# Use three primary pairs. Keep the other 4,698 summits fixed.
# Influence is the complete estimate minus the estimate after omission,
# so a positive value indicates a stronger response with this site.
selected <- d$relative_new
m <- data$values$map30[,c(1:3,5:7)]
share <- sweep(m[selected,],2L,colSums(m[selected,]),"/")
response <- function(keep) {
  contrast <- log2(colMeans(m[keep,])/colMeans(m[!selected,]))
  paired_or_welch(contrast)$estimate
}
total <- response(selected)
drop <- vapply(which(selected),function(i) response(selected & seq_along(selected)!=i),0)
contributions <- d[selected,.(landmark,chrom,center,nearest_name,map30_LFC)]
contributions[,ctrl_frac:=rowMeans(share[,1:3])]
contributions[,mut_frac:=rowMeans(share[,4:6])]
contributions[,weighted_signal:=rowMeans(m[selected,])]
contributions[,drop_effect:=drop]
contributions[,influence:=total-drop_effect]
print(head(contributions[order(-influence)]))
write_precise(contributions[order(-influence)],file.path(out,"ring_influence.tsv"))
saveRDS(contributions,file.path(out,"ring_contributions.rds"))
cat("Full relative change",total,"log2. Saved RING1B frequencies and contributions under",out,"\n")
