# 61_state_mixture/section_61j_marker_constraints.R
# Can a common pair of normal mixtures explain the distant marker fold changes?
# Unit: one marker group with an observed ratio of arithmetic means.
# Inputs: 61i model profiles and library observations.
# Outputs: 61_state_mixture/tables/marker_example.tsv, marker_inequalities.tsv, example_mixtures.tsv.
# Working directory: research/R
# Rscript 61_state_mixture/section_61j_marker_constraints.R

source("shared/precision.R")
source("61_state_mixture/states.R")
source("61_state_mixture/site_panels.R")
source("61_state_mixture/library_effects.R")
source("61_state_mixture/state_model.R")
source("61_state_mixture/state_lp.R")
out <- "61_state_mixture/tables"
inputs <- readRDS(file.path(out,"model_inputs.rds"))
data.table::setDTthreads(1L)

# 1. The marker test uses no ATAC observations from nominated regions.
# Reserve the male reference profiles for the markers ranked in the female atlas.
example <- specification(train="F")
d <- model_panels(inputs,example)$d
target <- subset(d,kind=="target")
markers <- subset(d,kind!="target")
print(table(markers$kind))
classes <- model_states("states")
model <- marker_model(markers,classes,origin="free",rule="simultaneous")
intervals <- data.frame(key=rownames(markers),base=markers$base,case=markers$case,
  effect=model$effect,se=markers$se,lower=model$effect-model$width,upper=model$effect+model$width)

# 2. For a marker with profile p, the lower limit L imposes
# 2^L * (p %*% c) <= p %*% m. The upper limit H reverses that inequality.
# Control weights sum to one. Mutant weights absorb a common recovery factor.
# Inspect both inequalities for the same marker in the 38-column matrix.
A <- coefficients_at(model)
colnames(A) <- c(paste0("ctrl_",classes),paste0("mut_",classes))
keys <- rep(intervals$key,2L)
side <- rep(c("upper","lower"),each=nrow(markers))
print(A[keys=="specific/P14diff",c("ctrl_P14diff","mut_P14diff","ctrl_P63mat","mut_P63mat")])
write_precise(data.frame(key=keys,side=side,A),file.path(out,"marker_inequalities.tsv"))
fit <- minimum_slack(model)
intervals$predicted <- fit$predicted
parts <- separate_mixtures(fit$weights)
weights <- data.frame(state=classes,control=parts$control,mutant=parts$mutant/sum(parts$mutant),
                      scale=sum(parts$mutant))
print(weights[weights$control>0 | weights$mutant>0,])

# 3. A feasible point establishes compatibility under these assumptions.
# It cannot identify the mixture uniquely. Section 61l asks what the entire
# feasible set allows at the held-out targets.
print(head(intervals))
write_precise(intervals,file.path(out,"marker_example.tsv"))
write_precise(weights,file.path(out,"example_mixtures.tsv"))
cat("Required extra log2 error",fit$error,"for",nrow(intervals),"groups. Saved to",out,"\n")
