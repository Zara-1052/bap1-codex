# 29_visibility/depth_age.R
# Estimate changes in the same twelve libraries while treating
# subsampling iterations as technical repeats.
source("29_visibility/scale_responses.R")
depth_summary <- function(results,meta,key) {
  v <- as.matrix(results$value)
  score <- rowMeans(v)
  repeats <- ncol(v)
  fits <- trials <- samples <- list()
  for (age in c("early","adult")) {
    index <- which(meta$stage==if (age=="early") "P12" else "adult")
    s <- meta[index]
    boot <- if (is.null(results$boot)) NULL else results$boot[,index,drop=FALSE]
    fits[[age]] <- reference_fit(score[index],s,boot)
    values <- v[index,,drop=FALSE]
    trials[[age]] <- group_change(t(values))
    samples[[age]] <- cbind(key,age=age,data.table(run=rep(s$key,each=repeats),
        condition=rep(s$condition,each=repeats),trial=rep(seq_len(repeats)-1L,nrow(s)),score=as.vector(t(values))))
  }
  age_effect <- reference_age(fits$early,fits$adult)
  estimates <- list(early=fits$early$row,adult=fits$adult$row,adult_minus_early=age_effect)
  trials$adult_minus_early <- trials$adult-trials$early
  rows <- lapply(names(estimates),function(age) {
    score <- trials[[age]]
    stopifnot(abs(mean(score)-estimates[[age]]$estimate)<1e-9)
    cbind(key,age=age,n_trials=repeats,trial_min=min(score),trial_max=max(score),estimates[[age]])
  })
  list(effects=rbindlist(rows,use.names=TRUE),samples=rbindlist(samples))
}

# A common difference of two responses either uses the matched
# chromosome draws or pairs the 20 thinnings by trial number.
# A recorded response is one value per library and recycles only
# along the trial axis.
depth_changes <- function(recorded,thin,metric) {
  by_ref <- function(s) {
    for (ref in mask_labels)
      s[[ref]]$rank_minus_usual <- profile_difference(s[[ref]]$rank,s[[ref]]$usual)
    s$full_minus_hard <- Map(profile_difference,s$full,s$hard)
    s
  }
  choose <- function(series) lapply(series,function(d)lapply(d,"[[",metric))
  a <- choose(recorded)
  b <- choose(thin)
  shift <- Map(function(u,v)Map(profile_difference,u,v),b,a)
  list(recorded=by_ref(a),equal_depth=by_ref(b),thin_minus_recorded=shift)
}
