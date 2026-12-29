# 29_marker_signals/section_29ms11_control_for_me1.R
# Is the H3K36me2-associated signal explained by starting H3K27me1 or by its change?
# Unit    one 36-rotation K36 model with additional H3K27me1 covariates in a training half
# Inputs  29ms05 complete panels, 29ms07 split scores and 29ms10 K36 baseline
# Outputs 29_marker_signals/tables/ conditional_me1 rows including assay halves, weights, failures and individual choices
# From research/R in mariner_env run
# Rscript 29_marker_signals/section_29ms11_control_for_me1.R

library(data.table)
setDTthreads(1L)
source("29_marker_signals/match_k36.R")
d <- marker_profiles()
k36 <- k36_panels(d,six=TRUE)
original <- readRDS(file.path(marker_root,"initial_comparison.rds"))
groups <- outcome_panels("map30")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
models <- list(original=character(),first=c("first","first_sq"),change=c("change","change_sq"),
              both=c("first","first_sq","change","change_sq"))

# 29ms11.1  Compare training covariates with the other measurement half ----
# A is the P63 collection in the Bap1 experiment and the first
# replicate of each age in normal cerebellum. Balance the starting
# level and change either separately or jointly, with squared terms.
for (label in forecast_sources) {
  prefix <- forecast_prefix(label,"conditional_me1")
  signal <- readRDS(paste0(forecast_prefix(label),"scores.rds"))$scores$map30
  fields <- if (label=="me1") c("ctrl","mut","delta") else c("P12","P94","P94_minus_P12")
  signals <- effects <- weights <- supports <- failed <- list()
  assignments <- list(original=original$picks)
  for (j in 1:2) {
    half <- names(signal)[j]
    train <- signal[[j]][[fields[1L]]]
    change <- signal[[j]][[fields[3L]]]
    extras <- cbind(first=train,first_sq=train^2,change=change,change_sq=change^2)
    other <- as.matrix(signal[[3L-j]][,fields,with=FALSE])
    for (method in names(models)) {
      tag <- paste(half,method,sep="_")
      fit <- if (method=="original") original else
         balance_center(d,k36,tag,extras[,models[[method]],drop=FALSE],workers)
      if (method!="original") assignments[[tag]] <- fit$picks
      failed[[tag]] <- fit$failures
      if (is.null(fit$weights)) next
      support <- copy(fit$support)
      support[,tag:=paste(half,method,sep="_")]
      supports[[tag]] <- support
      w <- fit$weights
      signed <- w[,1L]-w[,2L]
      assigned <- colSums(signed*extras)
      held <- colSums(signed*other)
      key <- data.table(label=label,selection=half,match=method,n_splits=nrow(support),
         training_first=assigned[1L],training_change=assigned[3L],held_first=held[1L],
         held_second=held[2L],held_change=held[3L],k36_held=mean(support$reserved))

      # 29ms11.2  Read out the original H3K27me3 libraries in both ages ----
      # A near-zero change in the training half is expected when
      # change itself is matched. The disjoint half has no constraint.
      result <- readout_by_age(d,groups,"original",w)
      effects[[tag]] <- cbind(key,result$effects)
      signals[[tag]] <- cbind(key,result$samples)
      weights[[tag]] <- data.table(landmark=d$landmark,tag=tag,high=w[,1L],low=w[,2L])
    }
  }
  estimates <- rbindlist(effects)
  print(estimates[statistic=="ratio",.(label,selection,match,training_change,held_change,k36_held,
                     early,adult,interaction,low,high)])
  write_precise(estimates,paste0(prefix,"effects.tsv"))
  write_precise(rbindlist(signals),paste0(prefix,"samples.tsv.gz"))
  write_precise(rbindlist(supports),paste0(prefix,"support.tsv"))
  write_precise(rbindlist(failed),paste0(prefix,"unsupported.tsv"))
  write_precise(rbindlist(weights),paste0(prefix,"weights.tsv.gz"))
  saveRDS(assignments,paste0(prefix,"membership.rds"))
  cat("Saved",nrow(estimates),"K36 estimates at",prefix,"\n")
}
