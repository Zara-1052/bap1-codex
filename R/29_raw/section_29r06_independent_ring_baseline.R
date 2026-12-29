# 29_raw/section_29r06_independent_ring_baseline.R
# Does the acquired-site comparison change after matching an independent RING1B control?
# Unit    a summit weighted by its overlap with the support of the other acquisition group
# Inputs  29r04 summit measurements and all four RING1B control libraries
# Outputs 29_raw/tables/ ten weighting schemes, effective sample sizes, differences and matching terms
# From research/R in mariner_env run
# Rscript 29_raw/section_29r06_independent_ring_baseline.R

library(data.table)
setDTthreads(1L)
source("29_raw/summit_fragments.R")
out <- raw_root
data <- readRDS(file.path(out,"ring_signals.rds"))
d <- data$sites
baseline <- data$values$map30[,1:3]
designs <- list(unweighted=character(),simple=ring_simple,context=ring_context,
     plot_control=c(ring_context,"ring_c"),raw_control=c(ring_context,"primary_ctrl"),
     other_control=c(ring_context,"earlier_ctrl"),
     other_control_sq=c(ring_context,"earlier_ctrl","earlier_sq"))
measures <- c("earlier_ctrl","primary_ctrl","ring_c","me3_c","e_me3_d","k36me2_d","ub_c","ub_d","ac_c","ac_d",
              "atac_c","pc_c")

# 29r06.1  Keep control and validation libraries apart ----
# Primary control measurements enter both selection and the eventual
# mutant-minus-control change under raw_control. Under other_control
# only the earlier pair provides the control used for matching.
d[,earlier_sq:=earlier_ctrl^2]
for (i in 1:3) {
  name <- paste0("left_out_",i-1L)
  value <- rowMeans(historical_log(baseline[,-i]+.25))
  d[,(name):=value]
  designs[[name]] <- c(ring_context,name)
}
print(d[1:4,.(landmark,earlier_ctrl,primary_ctrl,left_out_0,left_out_1,left_out_2)])
print(designs$other_control)

# 29r06.2  Inspect the residual differences in all ten comparisons ----
# Weight 54 acquisitions against the remaining sites. The weighted
# raw difference and the standardized imbalance have different units.
raw <- as.matrix(d[,..measures])
weights <- support <- balance <- list()
for (model in names(designs)) {
  fields <- designs[[model]]
  design <- if (length(fields)) as.matrix(d[,..fields]) else matrix(0,nrow(d),0L)
  fit <- overlap_weights(d$relative_new,design)
  a <- fit$high
  b <- fit$low
  worst <- if (nrow(fit$balance)) max(abs(fit$balance$weighted_smd)) else 0
  differences <- as.data.table(crossprod(a-b,raw))
  setnames(differences,paste0(measures,"_diff"))
  model_fit <- data.table(model,k=length(fields),ess_new=1/sum(a^2),ess_rest=1/sum(b^2),
                          max_new=max(a),max_rest=max(b),max_abs_smd=worst)
  support[[model]] <- cbind(model_fit,differences)
  weights[[model]] <- data.table(landmark=d$landmark,model,w_new=a,w_rest=b)
  balance[[model]] <- fit$balance
}
summary <- rbindlist(support)
print(summary[,.(model,ess_new,ess_rest,earlier_ctrl_diff,primary_ctrl_diff,me3_c_diff,max_abs_smd)])
write_precise(summary,file.path(out,"ring_match_support.tsv"))
write_precise(rbindlist(weights),file.path(out,"ring_weights.tsv.gz"))
write_precise(rbindlist(balance,idcol="model"),file.path(out,"ring_balance.tsv"))
saveRDS(weights,file.path(out,"ring_weights.rds"))
cat("Saved",length(weights),"baseline comparisons under",out,"\n")
