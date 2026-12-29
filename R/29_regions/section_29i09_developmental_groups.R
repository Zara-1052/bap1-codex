# 29_regions/section_29i09_developmental_groups.R
# Which sites can distinguish a regional developmental association from a local chromatin difference?
# Unit    a primary site in the outer quarters of a public reference variable
# Inputs  29i04 measurements and 29i07 eight-digit sequence and input-exclusion handoff
# Outputs 29_regions/tables/ location-specific eligibility, training thresholds, tests, support and weights
# From research/R in mariner_env run
# Rscript 29_regions/section_29i09_developmental_groups.R

library(data.table)
setDTthreads(1L)
source("29_regions/regional_matching.R")
out <- regional_root
inputs <- regional_inputs()
d <- inputs$sites[inputs$valid]
fields <- unique(c(regional_scores,regional_readouts))
stopifnot(all(complete.cases(d[,..fields])))
eligibility <- inputs$sites[,.(landmark,chrom,center)]
for (zone in regional_windows) eligibility[,(paste0("valid_",zone)):=inputs$values[[zone]]$valid]
eligibility[,included:=inputs$valid]
print(eligibility[included==FALSE])
write_precise(eligibility,file.path(out,"regional_match_eligibility.tsv.gz"))

# 29i09.1  Learn both boundaries on the training chromosomes ----
# The primary comparison ranks sites by change at 11–50 kb in
# the independent reference. Apply the same two limits to held-out
# sites and to the combined analysis, including tied boundaries.
first <- d[held==FALSE,quantile(outer_P21mP7,c(.25,.75))]
print(first)
example <- d[outer_P21mP7<=first[1L] | outer_P21mP7>=first[2L]]
print(example[1:3,.(landmark,outer_P21mP7,center_P21mP7,outer_gc,outer_cpg)])
print(colnames(regional_covariates(example,"regional")))

# 29i09.2  Keep richer designs limited to their original four scores ----
# The reference and genotype measurements need not be independent
# of common sequence features. Check that the requested groups can
# be balanced before comparing their laboratory responses.
details <- fits <- assignments <- list()
for (score in regional_scores) {
  limits <- quantile(d[[score]][!d$held],c(.25,.75),names=FALSE)
  for (scope in c("all","holdout")) {
    available <- if (scope=="all") d else d[held==TRUE]
    value <- available[[score]]
    keep <- value<=limits[1L] | value>=limits[2L]
    x <- available[keep]
    high <- x[[score]]>=limits[2L]
    assignments[[length(assignments)+1L]] <- data.table(score,scope,landmark=x$landmark,
                                          value=x[[score]],high)
    for (method in regional_methods(score)) {
      design <- regional_covariates(x,method)
      id <- data.table(score,scope,model=method)
      thresholds <- data.table(n=nrow(available),low_cut=limits[1L],high_cut=limits[2L],
                               n_high=sum(high),n_low=sum(!high))
      fit <- tryCatch(overlap_weights(high,design),BalanceFailure=function(e)e)
      if (inherits(fit,"BalanceFailure")) {
        details[[length(details)+1L]] <- cbind(id,thresholds,
               data.table(supported=FALSE,reason=conditionMessage(fit)))
        next
      }
      h <- fit$high
      l <- fit$low
      worst <- if (nrow(fit$balance)) max(abs(fit$balance$weighted_smd)) else 0
      diagnostics <- data.table(supported=TRUE,ess_high=1/sum(h^2),ess_low=1/sum(l^2),
                       max_high=max(h),max_low=max(l),max_smd=worst)
      details[[length(details)+1L]] <- cbind(id,thresholds,diagnostics)
      fits[[length(fits)+1L]] <- cbind(id,data.table(landmark=x$landmark,upper=h,lower=l))
    }
  }
}
support <- rbindlist(details,fill=TRUE)
print(support[,.(accepted=sum(supported),failed=sum(!supported)),by=.(scope,model)])
weights <- rbindlist(fits)
write_precise(support,file.path(out,"regional_balance.tsv"))
write_precise(weights,file.path(out,"regional_weights.tsv.gz"))
write_precise(rbindlist(assignments),file.path(out,"regional_selected.tsv.gz"))
saveRDS(fits,file.path(out,"regional_weights.rds"))
cat("Saved",length(fits),"supported regional tests among",nrow(support),"attempts in",out,"\n")
