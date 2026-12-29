# 29_marker_signals/section_29ms08_rank_by_me1.R
# Do summits selected by H3K27me1 predict the H3K27me3 contrast in other preparations?
# Unit    one control level, mutant level or age-specific change and one training split of H3K27me1
# Inputs  29ms05 normalized counts, 29ms07 independent scores and 29j01 H3K27me3 events
# Outputs 29_marker_signals/tables/ me1 matching records, split support, event frequencies, weights and exclusions
# From research/R in mariner_env run
# Rscript 29_marker_signals/section_29ms08_rank_by_me1.R

library(data.table)
setDTthreads(1L)
source("29_marker_signals/independent_halves.R")
d <- marker_profiles()
events <- c("relative_new","cross","positive_both","GT1")
example <- readRDS(paste0(forecast_prefix("me1"),"scores.rds"))$scores$map30
fit <- forecast_fit(d,example$A$delta,example$B$delta,"local")
print(fit$support)
print(head(fit$pick$landmark))

# 29ms08.1  Select the outer quarters separately within each split ----
# Include ties at the quartile, including a large set of identical
# counts in a sparsely measured normal reference. Stop that fit if
# the two thresholds would admit a site to both arms.
for (label in forecast_sources) {
  prefix <- forecast_prefix(label)
  data <- readRDS(paste0(prefix,"scores.rds"))
  stopifnot(identical(data$landmark,d$landmark))
  audit <- records <- assignments <- failures <- list()
  pooled <- list()
  for (mode in forecast_modes) {
    scores <- data$scores[[mode]]
    adult <- marker_inputs("adult")$measurements[[mode]]$rate
    x <- adult_baseline(d,adult)
    models <- if (mode=="map30") forecast_models else c("local","joint")
    for (field in names(scores$A)) for (method in models) {
      fits <- list()
      for (j in 1:2) {
        key <- data.table(source=label,mode=mode,split=j-1L,score=field,match=method)
        chosen <- scores[[j]][[field]]
        reserved <- scores[[3L-j]][[field]]
        fit <- tryCatch(forecast_fit(x,chosen,reserved,method),BalanceFailure=function(e)e)
        if (inherits(fit,"BalanceFailure")) {
          failures[[length(failures)+1L]] <- cbind(key,error=conditionMessage(fit))
          next
        }
        fits[[length(fits)+1L]] <- fit$weights
        audit[[length(audit)+1L]] <- cbind(key,fit$support)
        assignments[[paste(mode,j-1L,field,method)]] <- fit$pick

        # 29ms08.2  Compare observed event frequencies before matching ----
        # Event denominators are the selected arms. Hold the two
        # groups together in every chromosome resample. With no
        # event in either arm a risk-ratio interval is unidentified.
        if (method=="raw") {
          i <- match(fit$pick$landmark,d$landmark)
          for (event in events) {
            rate <- as.data.table(event_comparison(d$chrom[i],fit$pick$high,d[[event]][i],
                                                   event,"extreme_only"))
            if (min(rate$events_case,rate$events_other)==0L)
              rate[,c("rr_lo","rr_hi"):=list(NA_real_,NA_real_)]
            records[[length(records)+1L]] <- cbind(key,rate)
          }
        }
      }

      # 29ms08.3  Retain pooled weights only for two supported splits ----
      if (length(fits)==2L) {
        weights <- (fits[[1L]]+fits[[2L]])/2
        stopifnot(all(abs(colSums(weights)-1)<1e-8))
        pooled[[length(pooled)+1L]] <- data.table(landmark=d$landmark,high=weights[,1L],low=weights[,2L],
                            source=label,mode=mode,score=field,match=method)
      }
    }
  }
  support <- rbindlist(audit)
  missing <- if (length(failures)) rbindlist(failures) else
      data.table(source=character(),mode=character(),split=integer(),score=character(),match=character(),error=character())
  print(support[mode=="map30" & match=="local",.(score,split,n_upper,n_lower,chosen,validation)])
  write_precise(support,paste0(prefix,"splits.tsv"))
  write_precise(missing,paste0(prefix,"failures.tsv"))
  write_precise(rbindlist(records),paste0(prefix,"events.tsv"))
  write_precise(rbindlist(pooled),paste0(prefix,"weights.tsv.gz"))
  saveRDS(assignments,paste0(prefix,"membership.rds"))
  cat(label,nrow(support),"supported,",nrow(missing),"failed,",length(pooled),"paired fits at",prefix,"\n")
}
