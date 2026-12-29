# 61_state_mixture/section_61o_marker_recovery.R
# Do loose control-level constraints identify a minimum mature contribution?
# Unit: one admissible interval for a state, a state change or a target ratio.
# Inputs: 61i normal profiles, bulk counts and marker labels.
# Outputs: 61_state_mixture/tables/level_{compatibility,weights,predictions}.tsv and level_examples.tsv.gz.
# Working directory: research/R
# Rscript 61_state_mixture/section_61o_marker_recovery.R

source("shared/precision.R")
source("61_state_mixture/states.R")
source("61_state_mixture/site_panels.R")
source("61_state_mixture/library_effects.R")
source("61_state_mixture/state_model.R")
source("61_state_mixture/state_lp.R")
source("61_state_mixture/ratio_bounds.R")
source("61_state_mixture/marker_limits.R")
out <- "61_state_mixture/tables"
inputs <- readRDS(file.path(out,"model_inputs.rds"))
widths <- c(1.5,2,3)
group_names <- c("earlier","P14diff","P14mat","P63mat","other")
data.table::setDTthreads(1L)

# 1. Each marker's predicted control value must lie within a given factor
# of the observed control mean. A log2 cap of two permits a fourfold error.
recovery_model <- function(markers,classes,width) {
  model <- marker_model(markers,classes,rule="simultaneous")
  low <- markers$base*2^(-width)
  high <- markers$base*2^width
  restricted <- rbind(low-model$profile,model$profile-high)
  model$restrictions <- cbind(restricted,0*restricted)
  model$low <- low
  model$high <- high
  model
}

# 2. Optimize the control and mutant fractions separately. The bound
# on their difference needs a common pair, as in 61l.
weight_range <- function(model,A,member,pad) {
  limits <- list()
  for (which in c("ctrl","mut")) {
    old <- which=="ctrl"
    objective <- if (old) c(member,model$zero) else c(model$zero,member)
    total <- if (old) model$control else model$mutant
    for (direction in c("high","low")) {
      x <- solve_linear(A,objective,total,maximize=direction=="high")
      check_mixture(model,x,pad)
      predicted <- as.vector(model$profile%*%separate_mixtures(x)$control)
      stopifnot(min(predicted-model$low)> -1e-6,max(predicted-model$high)<1e-6)
      limits[[paste(which,direction,sep="_")]] <- sum(objective*x)
    }
  }
  as.data.frame(limits)
}
compatibility <- estimates <- examples <- predictions <- list()
for (arm in c("F","M")) {
  spec <- specification(train=arm)
  record <- model_panels(inputs,spec)
  markers <- subset(record$d,kind!="target")
  for (key in c("states","fine_bg")) for (width in widths) {
    classes <- model_states(key)
    model <- recovery_model(markers,classes,width)
    for (pad in c(0,.15)) {
      meta <- data.frame(train=arm,ref=spec$reference,classes=key,log_cap=width,slack=pad)
      A <- coefficients_at(model,pad)
      x <- feasible_weights(A,model$control)
      compatibility[[length(compatibility)+1L]] <- data.frame(meta,admitted=!is.null(x))
      cat(arm,key,width,"log2 cap, slack",pad,"admitted",!is.null(x),"\n")
      if (is.null(x)) next
      check_mixture(model,x,pad)
      for (name in group_names) {
        member <- state_indicator(classes,name)
        limits <- weight_range(model,A,member,pad)
        shift <- data.frame(shift_max=NA_real_,attained=NA_real_,n_lp=NA_integer_)
        if (name %in% c("earlier","P14diff","P14mat")) {
          fit <- bound_change(A,member,positive=TRUE,tolerance=.004)
          shift <- data.frame(shift_max=fit$bound,attained=fit$attained,n_lp=fit$n)
          examples[[length(examples)+1L]] <- mixture_witness(fit$weights,classes,meta,"shift",name,"max")
        }
        estimates[[length(estimates)+1L]] <- data.frame(meta,group=name,limits,shift)
      }

      # 3. Use the marker constraints only. The target responses remain
      # outside the linear program until choosing the objective to bound.
      pairs <- paired_limits(record,model,meta,primary_pairs[1:3],.01)
      predictions[[length(predictions)+1L]] <- pairs$summary
      examples[[length(examples)+1L]] <- pairs$weights
    }
  }
}
weights <- do.call(rbind,estimates)
print(subset(weights,slack==0 & log_cap==2))
write_precise(do.call(rbind,compatibility),file.path(out,"level_compatibility.tsv"))
write_precise(weights,file.path(out,"level_weights.tsv"))
write_precise(do.call(rbind,predictions),file.path(out,"level_predictions.tsv"))
write_precise(do.call(rbind,examples),file.path(out,"level_examples.tsv.gz"))
cat("Saved control-level sensitivity in",out,"\n")
