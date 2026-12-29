# 23_active_domains/section_23d_models.R
# Does the association remain when H2AK119ub change is modeled continuously?
# Unit: segment-level H3K27me3 mutant and control fragment counts for one pair.
# Inputs: held-out and all-date covariate profiles from 23a.
# Outputs: tables/glm_coefficients.tsv, sensitivity_covariate_sources.tsv
# and prior-pair versions. Logged effects are in base 2.
# Working directory: research/R
# Rscript 23_active_domains/section_23d_models.R

# With BAP1_PEAK_START=workbook, read the inclusive full peaks and
# keep the alternative results separately under 23_peak_coordinates.
source("23_peak_coordinates/full_peak_definition.R")
library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("23_active_domains/segment_profiles.R")
source("23_active_domains/segment_balance.R")
out <- peak_result_dir("23_active_domains","tables")
overlay <- c("ov_up","ov_down","ov_inv")
models <- list(a_overlay_cov=c(overlay,balance_terms),
               a0_overlay_only=overlay,
               b_ubchange_cov_noAcChange=c("ub_change",setdiff(balance_terms,"ac_change")),
               c_ubchange_acchange_cov=c("ub_change",balance_terms),
               d_overlay_ubchange_cov=c(overlay,"ub_change",balance_terms),
               e_acchange_only_cov_noUb=setdiff(balance_terms,"ub_ctrl"))
names(models) <- c("a_overlay+cov","a0_overlay_only","b_ubchange+cov_noAcChange",
                   "c_ubchange+acchange+cov","d_overlay+ubchange+cov","e_acchange_only+cov_noUb")

# 23d.1  Model mutant counts conditional on the pair total ----
# Retain only nonempty segments. Center and scale after the exclusion.
# The offset is log of the two readable library sizes. The remaining
# logit is a change in the log of the share ratio.
fit_segments <- function(data,fields) {
  rows <- which(data$mut + data$ctrl > 0)
  observed <- data[rows]
  x <- as.matrix(observed[, ..fields])
  standardized <- scale(x,center=TRUE,scale=TRUE)
  sd <- attr(standardized,"scaled:scale")
  design <- cbind(intercept=1,standardized)
  offset <- log(observed$depth_mut/observed$depth_ctrl)
  response <- cbind(observed$mut,observed$ctrl)
  fit <- glm.fit(design,response,family=binomial(),offset=offset,
                 control=glm.control(epsilon=1e-12,maxit=100L))
  stopifnot(fit$converged,fit$rank==ncol(design))

  # Cluster scores by chromosome. Use the number of included segments
  # for the finite-sample correction. Biological agreement across pairs
  # is a separate question from this within-pair sampling uncertainty.
  n <- nrow(design)
  p <- ncol(design)
  trials <- rowSums(response)
  probability <- fit$fitted.values
  information <- crossprod(design*sqrt(trials*probability*(1-probability)))
  inverse <- solve(information)
  score <- design*(observed$mut-trials*probability)
  block <- rowsum(score,observed$chrom)
  groups <- nrow(block)
  correction <- groups/(groups-1) * (n-1)/(n-p)
  covariance <- correction * inverse %*% crossprod(block) %*% inverse
  slope <- fit$coefficients[-1L] / log(2)
  list(table=data.table(term=fields,coef_log2_per_sd=slope,se_log2_per_sd=sqrt(diag(covariance)[-1L])/log(2),
                        sd=sd,coef_log2_per_unit=slope/sd,n_seg=n),
       included=observed$seg,excluded=data$seg[-rows],design=design,offset=offset[1],score=block,
       covariance=covariance)
}
add_calls <- function(x) {
  x[, c("ov_up","ov_down","ov_inv"):=list(as.numeric(ovl==1L),as.numeric(ovl==2L),as.numeric(ovl==3L))]
  x
}
example <- add_calls(read_pair(1L))
fit <- fit_segments(example,models[[1]])
print(fit$table)
cat(length(fit$excluded),"segments with zero counts in both libraries\n")
saveRDS(fit,file.path(out,"first_pair_design.rds"))

# 23d.2  Vary the predictors without changing which outcome is modeled ----
# The two additional designs test correction for other-date technical
# covariance and adjustment for the evaluated pair's own control. The
# latter risks regression to the mean and is a sensitivity only.
for (historical in c(FALSE,TRUE)) {
  destination <- if (historical) file.path(out,"historical") else out
  betas <- alternatives <- list()
  for (p in 1:4) {
    d <- add_calls(read_pair(p,historical))
    for (spec in names(models)) {
      fitted <- fit_segments(d,models[[spec]])
      betas[[paste(p,spec)]] <- cbind(pair=p,model=spec,fitted$table)
    }
    for (variant in c("heldout","all_libraries","heldout_plus_own_me3")) {
      profile <- if (variant=="all_libraries") add_calls(read_pair(p,historical,TRUE)) else d
      extra <- if (variant=="heldout_plus_own_me3") "me3_ctrl_own_diag" else character()
      terms <- c(balance_terms,extra)
      design <- moment_matrix(profile,terms,c(squares,extra))
      target <- which(profile$ovl==1L)
      target_mean <- weighted_moments(design[target,],profile$n_bins[target])
      for (label in c("none","invariant")) {
        subset <- which(profile$ovl==ifelse(label=="none",0L,3L))
        fit <- balance_territory(design[subset,],profile$n_bins[subset],target_mean)
        difference <- pair_response(profile,target)-
                      pair_response(profile,subset,fit$mass/profile$n_bins[subset])
        alternatives[[paste(p,variant,label)]] <- data.table(pair=p,variant,method="ebal_squares",comparator=label,
              excess=difference,ess_comp=effective_n(fit$mass),ub_change_comp=sum(fit$mass*profile$ub_change[subset]))
      }
      coefficients <- fit_segments(profile,c(overlay,terms))$table
      alternatives[[paste(p,variant,"glm")]] <- coefficients[term %in% c("ov_up","ov_inv"),
               .(pair=p,variant=variant,method="glm_overlay+cov",comparator="none(baseline)",
                 term,excess=coef_log2_per_unit)]
    }
    cat(format(Sys.time()), "Pair",p,"earlier P12",historical,"complete\n")
  }
  results <- rbindlist(betas)
  print(results[term %in% c("ov_up","ub_change","ac_change"),
                .(average=mean(coef_log2_per_unit),positive=sum(coef_log2_per_unit>0)),by=.(model,term)])
  write_precise(results,file.path(destination,"glm_coefficients.tsv"))
  write_precise(rbindlist(alternatives,fill=TRUE),file.path(destination,"sensitivity_covariate_sources.tsv"))
}
old <- fread(file.path(out,"historical/glm_coefficients.tsv"))
current <- fread(file.path(out,"glm_coefficients.tsv"))
comparison <- merge(old,current,by=c("model","term","pair"),suffixes=c("_half","_full"))
comparison[, delta:=coef_log2_per_unit_full-coef_log2_per_unit_half]
comparison[, reversal:=sign(coef_log2_per_unit_full)!=sign(coef_log2_per_unit_half)]
write_precise(comparison,file.path(out,"coefficient_changes.tsv"))
cat("Saved segment models and P12 sensitivity under",out,"\n")
