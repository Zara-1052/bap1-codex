# 61_state_mixture/section_61ab_mixture_examples.R
# Which actual pairs of normal mixtures can meet the distant ratio intervals?
# Unit: one admissible control and mutant weight per state, estimated jointly.
# Inputs: 61aa distant profiles, 61i and 61q target profiles, 61a state totals.
# Outputs: 61_state_mixture/tables/witness_{trials,weights,predictions}.tsv.
# Working directory: research/R
# Rscript 61_state_mixture/section_61ab_mixture_examples.R

source("shared/precision.R")
source("61_state_mixture/states.R")
source("61_state_mixture/site_panels.R")
source("61_state_mixture/library_effects.R")
source("61_state_mixture/state_model.R")
source("61_state_mixture/state_lp.R")
source("61_state_mixture/exchange.R")
source("61_state_mixture/paired_constraints.R")
source("61_state_mixture/explicit_mixtures.R")
out <- "61_state_mixture/tables"
profiles <- readRDS(file.path(out,"distant_profiles.rds"))
inputs <- readRDS(file.path(out,"model_inputs.rds"))
matched <- readRDS(file.path(out,"heldout_inputs.rds"))
states <- read.delim(file.path(out,"states.tsv"))
data.table::setDTthreads(1L)

# 1. Four starting pairs allow different adult controls. Use the smallest
# achieved residual across starts and report the other local solutions too.
adult <- tapply(states$anchor_signal,states$state,sum)[state_names]
adult[early_states] <- 0
starts <- list(pure=starting_mixture("pure",states),mixed=starting_mixture("mixed",states),
               reference=adult/sum(adult),glia=c(.7,rep(0,8L),rep(.03,10L)))
trials <- examples <- predictions <- list()
for (arm in c("F","M")) {
  data <- witness_data(arm,profiles,inputs,matched)
  measures <- data$observed
  # Verify all derivatives by symmetric finite differences at an interior point.
  x <- c(seq(1,2,length.out=19L),seq(2,1,length.out=19L))
  x <- x/sum(x[1:19])
  analytic <- ratio_derivative(x,data$a,data$b)$gradient
  finite <- vapply(seq_along(x),function(i) {
    delta <- 1e-7*as.numeric(seq_along(x)==i)
    (ratio_derivative(x+delta,data$a,data$b)$ratio-ratio_derivative(x-delta,data$a,data$b)$ratio)/2e-7
  },numeric(nrow(data$a)))
  stopifnot(max(abs(analytic-finite))<2e-6)

  # 2. Reserve every target measurement for prediction. The first 47
  # ratios are the quantitative distant markers. The next seven are the
  # separately selected age markers. The last six are never fitted.
  for (n in c(47L,54L)) for (restricted in c(TRUE,FALSE)) {
    critical <- qt(1-.025/n,df_library)
    i <- seq_len(n)
    meta <- data.frame(train=arm,ref=unname(held_out[arm]),n=n,prior=restricted)
    fits <- list()
    for (name in names(starts)) {
      fit <- search_mixtures(data$a[i,],data$b[i,],measures[i,],starts[[name]],restricted)
      trials[[length(trials)+1L]] <- data.frame(meta,initial=name,critical=critical,status=fit$status,
        message=fit$message,iterations=fit$iterations,max_t=fit$score,admitted=fit$score<=critical)
      fits[[name]] <- fit
    }
    best <- names(which.min(vapply(fits,"[[",0,"score")))
    chosen <- fits[[best]]
    label <- data.frame(meta,starting_point=best,max_t=chosen$score,critical=critical,
                        admitted=chosen$score<=critical)
    cat(arm,n,restricted,best,"max t",chosen$score,"critical",critical,"admitted",label$admitted,"\n")
    examples[[length(examples)+1L]] <- data.frame(label,state=state_names,ctrl=chosen$ctrl,
      mut=chosen$mut,difference=chosen$mut-chosen$ctrl,row.names=NULL)

    # 3. Check the fitted example and then evaluate all held-out target ratios.
    predicted <- expected_fold(data$profile,chosen$ctrl,chosen$mut)
    names(predicted) <- rownames(data$profile)
    estimated <- predicted[data$first]-predicted[data$second]
    difference <- measures$effect-estimated
    if (label$admitted) stopifnot(all(abs(difference[i])<=measures$se[i]*critical))
    predictions[[length(predictions)+1L]] <- data.frame(label,a=data$first,b=data$second,
      used=seq_along(estimated)<=n,predicted=estimated,measured=measures$effect,se=measures$se,
      discrepancy=difference,row.names=NULL)
  }
}
write_precise(do.call(rbind,trials),file.path(out,"witness_trials.tsv"))
write_precise(do.call(rbind,examples),file.path(out,"witness_weights.tsv"))
write_precise(do.call(rbind,predictions),file.path(out,"witness_predictions.tsv"))
cat("Saved all local solutions and held-out predictions to",out,"\n")
