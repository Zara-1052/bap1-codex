# 61_state_mixture/marker_limits.R
# Assumptions for the marker-only analysis. A small extra allowance is a
# sensitivity to transfer error, independent of the sampling interval.
marker_settings <- function(grid,arm) {
  default <- specification(train=arm)
  if (grid=="main") {
    scenarios <- data.frame(classes=rep(c("states","fine_bg"),each=2L),
                            origin=rep(c("free","dominant"),2L))
    points <- data.frame(rule=c("marginal",rep("simultaneous",3L)),slack=c(.05,0,.15,.30))
    return(do.call(rbind,lapply(seq_len(nrow(scenarios)),function(i) {
      data.frame(specification(train=arm,classes=scenarios$classes[i]),
                 origin=scenarios$origin[i],fixed=FALSE,points,row.names=NULL)
    })))
  }
  stopifnot(grid=="sensitivity")
  alternate <- rbind(specification(train=arm,split="22"),
    specification(train=arm,mode=c("buffer","wide","partial","distant")),
    specification(train=arm,assay=assays[-1]),
    specification(train=arm,markers=c("specific","distal","bright","no_similar","pair","published")),
    specification(train=arm,classes=c("mature","granule","states_bg","no_rare","fine")))
  settings <- rbind(data.frame(alternate,origin="free",fixed=FALSE),
    data.frame(default,origin=c("pure","half","adult","free"),fixed=c(FALSE,FALSE,FALSE,TRUE)))
  data.frame(settings,rule="simultaneous",slack=.15)
}

# Return the nonzero weights of a feasible mixture pair that achieves an
# inner limit. Normalize control and mutant separately and retain the scale.
mixture_witness <- function(x,classes,metadata,task,target,bound) {
  i <- seq_along(classes)
  ctrl <- x[i]
  mut <- x[-i]
  included <- ctrl!=0 | mut!=0
  data.frame(metadata,task=task,target=target,bound=bound,scale=sum(mut)/sum(ctrl),
             state=classes[included],ctrl=ctrl[included]/sum(ctrl),mut=mut[included]/sum(mut),
             row.names=NULL)
}

# Find the smallest and largest attainable fold at one held-out target.
target_limits <- function(record,model,meta,targets) {
  A <- coefficients_at(model,meta$slack)
  bounds <- weights <- list()
  for (name in targets) {
    label <- record$d[name,]
    p <- as.numeric(label[model$classes])
    stopifnot(all(p>0))
    low <- optimize_fold(A,p,FALSE)
    high <- optimize_fold(A,p,TRUE)
    for (side in c("min","max")) {
      x <- if (side=="min") low$weights else high$weights
      check_mixture(model,x,meta$slack)
      weights[[length(weights)+1L]] <- mixture_witness(x,model$classes,meta,"panel",name,side)
    }
    bounds[[name]] <- data.frame(meta,target=name,number=label$number,effect=label$effect,
      lo=label$lo,hi=label$hi,se=label$se,pred_min=low$value,pred_max=high$value,
      residual_lower=label$lo-high$value,residual_upper=label$hi-low$value)
  }
  list(summary=do.call(rbind,bounds),weights=do.call(rbind,weights))
}

# A paired effect must arise from the same mixture pair at both targets.
# Keep both the attainable inner endpoint and the conservative outer bound.
paired_limits <- function(record,model,meta,pairs,tolerance) {
  A <- coefficients_at(model,meta$slack)
  z <- linearized(record$v)
  estimates <- weights <- list()
  for (pair in pairs) {
    d <- record$d[pair,]
    profile <- as.matrix(d[model$classes])
    stopifnot(min(profile)>0)
    observed <- library_effect(z[pair[1],]-z[pair[2],],exact=FALSE)
    stopifnot(abs(observed$effect-d$effect[1]+d$effect[2])<1e-10)
    low <- bound_ratio(A,profile[2,],profile[1,],tolerance)
    high <- bound_ratio(A,profile[1,],profile[2,],tolerance)
    stopifnot(-low$bound<=high$bound+1e-6,-low$attained<=high$attained+1e-6)
    for (side in c("min","max")) {
      x <- if (side=="min") low$weights else high$weights
      check_mixture(model,x,meta$slack)
      weights[[length(weights)+1L]] <- mixture_witness(x,model$classes,meta,
        "contrast",paste(pair,collapse="/"),side)
    }
    estimates[[length(estimates)+1L]] <- data.frame(meta,group=pair[1],comparison=pair[2],
      observed[c("effect","se","lo","hi")],pred_min=-low$bound,pred_max=high$bound,
      attained_min=-low$attained,attained_max=high$attained,n_lp=low$n+high$n,
      residual_lower=observed$lo-high$bound,residual_upper=observed$hi+low$bound)
  }
  list(summary=do.call(rbind,estimates),weights=do.call(rbind,weights))
}

# These are changes on the denominator scale. Each extreme can require a
# different pair of weights. Adding maximal shifts is not meaningful.
weight_limits <- function(model,meta,groups,tolerance=.003) {
  A <- coefficients_at(model,meta$slack)
  estimates <- weights <- list()
  for (name in groups) for (positive in c(TRUE,FALSE)) {
    member <- state_indicator(model$classes,name)
    fit <- bound_change(A,member,positive,tolerance)
    check_mixture(model,fit$weights,meta$slack)
    parts <- separate_mixtures(fit$weights)
    old <- sum(parts$control*member)
    new <- sum(parts$mutant*member)/sum(parts$mutant)
    sign <- if (positive) 1 else -1
    side <- if (positive) "max" else "min"
    stopifnot(abs(new-old-sign*fit$attained)<1e-6)
    k <- length(estimates)+1L
    estimates[[k]] <- data.frame(meta,group=name,bound=side,limit=sign*fit$bound,
        attained=new-old,ctrl=old,mut=new,n_lp=fit$n)
    weights[[k]] <- mixture_witness(fit$weights,model$classes,meta,"weight",name,side)
  }
  list(summary=do.call(rbind,estimates),weights=do.call(rbind,weights))
}
