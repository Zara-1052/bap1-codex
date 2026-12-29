# 61_state_mixture/section_61n_control_exchange.R
# What changes if the baseline comes from observed controls instead of a pure P63 profile?
# Unit: a fraction of the observed distant-site ATAC signal replaced by normal profiles.
# Inputs: 61i group measurements and normal atlas profiles.
# Outputs: 61_state_mixture/tables/control_{exchange.tsv.gz,limits.tsv,predictions.tsv,feasibility.tsv}.
# Working directory: research/R
# Rscript 61_state_mixture/section_61n_control_exchange.R

source("shared/precision.R")
source("61_state_mixture/states.R")
source("61_state_mixture/site_panels.R")
source("61_state_mixture/library_effects.R")
source("61_state_mixture/state_model.R")
source("61_state_mixture/state_lp.R")
source("61_state_mixture/exchange.R")
out <- "61_state_mixture/tables"
inputs <- readRDS(file.path(out,"model_inputs.rds"))
tests <- c(quantitative_pairs[c(2,1,5,7)],primary_pairs)
settings <- data.frame(rule=c("marginal","simultaneous","simultaneous"),pad=c(.05,0,.15))
data.table::setDTthreads(1L)

# 1. For a held-out collection the baseline uses controls from the other
# collection. Its observations are excluded from the genotype effect.
control_template <- function(record,test) {
  d <- record$d
  v <- record$v
  if (test=="all") {
    d$input_control <- d$base
    z <- linearized(v)
    df <- 9L
  } else {
    d$input_control <- rowMeans(v[,batch!=test & !mutant])
    z <- matrix(0,nrow(v),ncol(v),dimnames=dimnames(v))
    for (label in c(FALSE,TRUE)) {
      j <- batch==test & mutant==label
      mu <- rowMeans(v[,j])
      z[,j] <- log2(mu)+(v[,j]/mu-1)/log(2)
    }
    ctrl <- z[,batch==test & !mutant]
    mut <- z[,batch==test & mutant]
    d$effect <- rowMeans(mut)-rowMeans(ctrl)
    d$se <- sqrt((apply(mut,1,var)+apply(ctrl,1,var))/3)
    df <- 4L
  }
  stopifnot(all(d$input_control>0))
  list(d=d,z=z,df=df)
}
ratio_of_means <- function(template,pair,test) {
  z <- template$z[pair[1],]-template$z[pair[2],]
  fit <- if (test=="all") library_effect(z,exact=FALSE) else single_collection(z,test)
  d <- template$d[pair,]
  stopifnot(abs(fit$effect-d$effect[1]+d$effect[2])<1e-9)
  fit[c("effect","lo","hi")]
}
example <- control_template(model_panels(inputs,specification()),"March")
print(example$d[primary_targets,c("base","input_control","effect","se")])

# 2. In the one-source calculation the normal donor replaces the same
# fraction of the baseline in both groups. Missing solutions are retained.
point <- limits <- predictions <- checks <- list()
for (arm in series) for (test in c("all","March","July")) {
  spec <- specification(train=arm)
  template <- control_template(model_panels(inputs,spec),test)
  d <- template$d
  meta <- data.frame(train=arm,reference=spec$reference,bulk_test=test)
  start <- c(input_control=1,setNames(rep(0,length(state_names)),state_names))
  for (pair in tests) {
    profile <- as.matrix(d[pair,names(start)])
    fit <- ratio_of_means(template,pair,test)
    for (donor in state_names[-1L]) {
      solution <- single_exchange(start,"input_control",donor,profile,fit)
      point[[length(point)+1L]] <- data.frame(meta,a=pair[1],b=pair[2],donor=donor,fit,solution)
    }
  }

  # 3. The control side now has exactly one allowed component. The mutant
  # can retain this empirical template or receive any of the normal states.
  markers <- subset(d,kind!="target")
  for (kind in c("states","fine_bg")) {
    classes <- c("input_control",model_states(kind))
    model <- marker_model(markers,classes,rule="point")
    model$restrictions <- rbind(c(as.numeric(classes!="input_control"),model$zero))
    for (i in seq_len(nrow(settings))) {
      rule <- settings$rule[i]
      pad <- settings$pad[i]
      family_size <- if (rule=="simultaneous") nrow(markers) else 1L
      model$width <- qt(1-.025/family_size,template$df)*markers$se
      A <- coefficients_at(model,pad)
      ok <- !is.null(feasible_weights(A,model$control))
      label <- data.frame(meta,classes=kind,rule=rule,slack=pad)
      checks[[length(checks)+1L]] <- data.frame(label,accepted=ok)
      if (!ok) next
      for (goal in c("noncontrol","earlier","P14diff","P14mat","early","other")) {
        member <- if (goal=="noncontrol") as.numeric(classes!="input_control") else state_indicator(classes,goal)
        target <- c(model$zero,member)
        low <- solve_linear(A,target,model$mutant,FALSE)
        high <- solve_linear(A,target,model$mutant,TRUE)
        check_mixture(model,low,pad)
        check_mixture(model,high,pad)
        limits[[length(limits)+1L]] <- data.frame(label,goal=goal,low=sum(target*low),high=sum(target*high))
      }

      # 4. The control ratio is fixed by the empirical template. On the
      # mutant side, condition the comparison group to have unit activity.
      for (pair in primary_pairs) {
        fit <- ratio_of_means(template,pair,test)
        profiles <- as.matrix(d[pair,classes])
        baseline <- profiles[1,1]/profiles[2,1]
        f <- c(model$zero,profiles[1,])
        g <- c(model$zero,profiles[2,])
        low <- solve_linear(A,f,g,FALSE)
        high <- solve_linear(A,f,g,TRUE)
        check_mixture(model,low,pad)
        check_mixture(model,high,pad)
        predictions[[length(predictions)+1L]] <- data.frame(label,group=pair[1],comparison=pair[2],fit,
          pred_min=log2(sum(f*low)/baseline),pred_max=log2(sum(f*high)/baseline))
      }
    }
  }
  cat("Reference selected in",arm,"evaluated in",spec$reference,"bulk test",test,"\n")
}
point <- do.call(rbind,point)
limits <- do.call(rbind,limits)
print(subset(point,bulk_test=="all" & train=="F" & donor=="P14diff",
             select=c(a,b,effect,q_point,q_min,q_max)))
print(subset(limits,classes=="states" & rule=="simultaneous" & slack==0 & goal=="earlier"))
write_precise(point,file.path(out,"control_exchange.tsv.gz"))
write_precise(limits,file.path(out,"control_limits.tsv"))
write_precise(do.call(rbind,predictions),file.path(out,"control_predictions.tsv"))
write_precise(do.call(rbind,checks),file.path(out,"control_feasibility.tsv"))
cat("Saved template tests in",out,"\n")
