# 29_polycomb/section_29e1_response_matching.R
# Which differences remain between the strongest and weakest H3K27me3 responses?
# Unit    a training, held-out or pooled active summit in the observed lower or upper quartile
# Inputs  29d1 matched sites and explicitly listed covariate panels
# Outputs 29_polycomb/tables/matching/ quartiles, model support, observed balance and individual weights
# From research/R in mariner_env run
# Rscript 29_polycomb/section_29e1_response_matching.R

library(data.table)
setDTthreads(1L)
source("29_polycomb/site_matching.R")
out <- match_root
dir.create(out,recursive=TRUE,showWarnings=FALSE)
scopes <- c("training","holdout","all")

# 29e1.1  Walk through the location-adjusted contrast first ----
# Select on the mean log2 H3K27me3 difference across the full
# 4,001 bp window. Compare the upper and lower quartiles at similar
# H2AK119ub, H3K27ac, sequence, accessibility and location.
training <- matching_population("training")
first <- outer_quarters(training,"me3_d")
design <- response_covariates(first$d,"loc","me3_d")
print(head(first$d[,.(landmark,me3_d,ub_d,ac_d,atac_c,gc)]))
print(colnames(design))
fit <- overlap_weights(first$high,design)
print(head(fit$balance))
cat("Location-adjusted effective group sizes",1/sum(fit$high^2),1/sum(fit$low^2),"\n")
saveRDS(list(landmark=first$d$landmark,design=design,fit=fit),file.path(out,"training_example.rds"))

# 29e1.2  Repeat on alternative response definitions and fixed chromosomes ----
# For a split response, include only the selection half's control
# signal in the location and state adjustments. The second half is
# reserved for examining agreement. Insufficient overlap is a result.
for (scope in scopes) {
  d <- matching_population(scope)
  supports <- weights <- balances <- list()
  for (grouping in names(response_groups)) {
    arms <- outer_quarters(d,grouping)
    for (mode in response_groups[[grouping]]) {
      key <- paste(grouping,mode)
      support <- data.table(grouping,mode,n=nrow(d),n_high=sum(arms$high),n_low=sum(!arms$high))
      design <- response_covariates(arms$d,mode,grouping)
      fit <- tryCatch(overlap_weights(arms$high,design),BalanceFailure=function(e)e)
      if (inherits(fit,"BalanceFailure")) {
        cat(scope,key,"not estimable",conditionMessage(fit),"\n")
        supports[[key]] <- cbind(support,data.table(reason=conditionMessage(fit)))
        next
      }
      upper <- fit$high
      lower <- fit$low
      supports[[key]] <- cbind(support,data.table(high_cut=arms$upper,low_cut=arms$lower,
          ess_high=1/sum(upper^2),ess_low=1/sum(lower^2),max_high=max(upper),max_low=max(lower)))
      if (nrow(fit$balance)) balances[[key]] <- cbind(as.data.table(fit$balance),data.table(grouping,mode))
      weights[[key]] <- data.table(landmark=arms$d$landmark,source=arms$d[[grouping]],
                              is_high=arms$high,w_high=upper,w_low=lower,grouping,mode)
    }
  }
  prefix <- file.path(out,paste0("branch_",scope,"_"))
  support <- rbindlist(supports,use.names=TRUE,fill=TRUE)
  print(support)
  write_precise(support,paste0(prefix,"support.tsv"))
  write_precise(rbindlist(balances),paste0(prefix,"balance.tsv"))
  write_precise(rbindlist(weights),paste0(prefix,"weights.tsv.gz"))
  saveRDS(weights,paste0(prefix,"weights.rds"))
}
cat("Saved reverse comparison support and weights in",out,"\n")
