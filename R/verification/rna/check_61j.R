# From research/R in mariner_env after replay_61j.py   Rscript verification/rna/check_61j.R
source("verification/rna/state_tables.R")
source("61_state_mixture/states.R")
source("61_state_mixture/site_panels.R")
source("61_state_mixture/library_effects.R")
source("61_state_mixture/state_model.R")
source("61_state_mixture/state_lp.R")
source("61_state_mixture/ratio_bounds.R")

# Compare all 63 raw observations, profile matrices and response inequalities
# using in-memory doubles recovered from the historical measurement functions.
baseline <- read_npz("verification/rna/61_designs.npz")
inputs <- read61("model_inputs.rds")
specs <- do.call(rbind,lapply(series,alternative_models))
compare_cells <- function(observed,reference,label) {
  stopifnot(identical(dim(observed),dim(reference)),length(observed)==length(reference))
  delta <- abs(observed-reference)
  data.frame(label=label,n=length(delta),unequal=sum(delta>0),max_abs=max(delta),
    first=if (any(delta>0)) which(delta>0)[1] else NA,largest=which.max(delta),
    outside=sum(delta>1e-12+1e-12*abs(reference)))
}
records <- list()
for (i in seq_len(nrow(specs))) {
  spec <- specs[i,]
  cohort <- model_panels(inputs,spec)
  d <- cohort$d
  marker <- subset(d,kind!="target")
  classes <- model_states(spec$classes)
  actual <- list(means=as.matrix(d[c("base","case","effect","se")]),values=cohort$v,
                 profile=as.matrix(d[classes]))
  for (rule in c("point","marginal","simultaneous")) {
    fit <- marker_model(marker,classes,rule=rule)
    actual[[rule]] <- coefficients_at(fit)
  }
  for (name in names(actual)) {
    label <- paste0("s",i,"_",name)
    records[[label]] <- compare_cells(actual[[name]],baseline[[label]],label)
  }
}
weights <- read61("example_mixtures.tsv")
x <- c(weights$control,weights$mutant*weights$scale)
y <- read61("marker_example.tsv")$predicted
records$x <- compare_cells(x,baseline$example_x,"weights")
records$y <- compare_cells(y,baseline$example_y,"predictions")
observed_A <- as.matrix(read61("marker_inequalities.tsv")[,-(1:2)])
records$A <- compare_cells(observed_A,baseline$s1_simultaneous,"example_matrix")
designs <- do.call(rbind,records)
write.table(designs,"verification/rna/61j.tsv",row.names=FALSE,quote=FALSE,sep="\t")
print(head(designs))
stopifnot(sum(designs$outside)==0L)

# Follow the original known-mixture tests, including the failed coarse grid.
p <- rbind(c(4,1,.5),c(2,3,1),c(1,1,4),c(5,6,3),c(4,2,4),c(1,4,4),c(9,2,.4))
c0 <- c(.8,.1,.1)
m0 <- c(.55,.3,.15)*1.12
change <- expected_fold(p,c0,m0)
exact <- fold_constraints(p,change,change)
recovered <- optimize_fold(exact,p[7,])
ratio <- bound_ratio(exact,p[1,],p[2,])
stopifnot(max(abs(recovered$weights/sum(recovered$weights[1:3])-c(c0,m0)))<=1e-6,
          abs(recovered$value-change[7])<=1e-6,abs(ratio$attained-change[1]+change[2])<=1e-6)
A <- control_constraints(c("P63mat","P14diff","Oligo"),"free",TRUE)
for (pair in list(c(1,2),c(2,3),c(5,7),c(3,1))) {
  a <- p[pair[1],]
  b <- p[pair[2],]
  estimate <- bound_ratio(A,a,b)
  allowed <- diff(range(log2(a/b)))
  stopifnot(estimate$attained-1e-6<=allowed,allowed<=estimate$bound+1e-6,
            estimate$bound-estimate$attained<.0041)
}
history <- read.delim("verification/rna/61_history.tsv")
for (j in 1:2) for (positive in c(FALSE,TRUE)) {
  estimate <- bound_change(A,c(1,0,0),positive,c(.002,.0001)[j])
  print(estimate)
  if (positive) stopifnot(abs(estimate$attained-history$attained[j])<1e-12,
    abs(estimate$bound-history$bound[j])<1e-12,estimate$n==history$count[j],
    (estimate$attained>.999)==(j==2L))
}

# Check the bisection step that encountered status 15 in the superseded
# solver. Minimize the greatest violation separately on the same system.
old <- read_npz("verification/rna/61_legacy_lp.npz")
info <- history[history$run=="diagnose_1",]
d <- model_panels(inputs,specification(classes=info$classes))$d
fit <- marker_model(subset(d,kind!="target"),model_states(info$classes),origin=info$origin,rule=info$rule)
now <- coefficients_at(fit,info$mid)
stopifnot(max(abs(now-old$A))<1e-12,all(old$g==fit$control))
historical <- solver$linprog(-old$f,A_ub=old$A,b_ub=array(0,nrow(old$A)),
    A_eq=matrix(old$g,nrow=1L),b_eq=list(1),method="highs-ds",options=solver_settings)
print(reticulate::py_to_r(historical$message))
stopifnot(grepl("HiGHS Status 15",reticulate::py_to_r(historical$message)))
stable <- feasible_weights(now,fit$control)
cat("At historical step",info$mid,"the revised test admits a mixture",!is.null(stable),"\n")
cat("Minimum extra width from the recovered observations",minimum_slack(fit)$error,"\n")
