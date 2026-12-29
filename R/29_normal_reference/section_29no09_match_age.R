# 29_normal_reference/section_29no09_match_age.R
# Can sites with contrasting normal age changes be compared at a common P94 level?
# Unit    one coding gene or active summit in a P12 by P94 library assignment and matching specification
# Inputs  29no05 sequence covariates and 29no06 retained measurements
# Outputs 29_normal_reference/tables/ age split assignments, support, failures, pooled masses and balance checks
# From research/R in mariner_env run
# Rscript 29_normal_reference/section_29no09_match_age.R

library(data.table)
setDTthreads(1L)
source("29_normal_reference/age_matching.R")
out <- normal_root
panels <- readRDS(file.path(out,"population_profiles.rds"))
populations <- c("long","sites")

# 29no09.1  Select with one normal library per age ----
# Compare a large P94 minus P12 change with a small change.
# Use the second P94 level for matching. A similar second
# measurement would make a mature-level explanation less likely.
d <- measurement_group("sites")
levels <- panels$sites$levels$density
first <- age_quarters(levels$normal,1L,1L)
print(first$bounds)
basic <- baseline_features("sites",d)
features <- quarter_design(basic,levels,"normal",2L)
example <- age_match(first,features,levels,1L,1L,"normal")
print(example$summary)
print(head(cbind(d[,.(landmark,chrom,center)],age_change=first$exposure,
      second_mature=features[,"normal_mature"],as.data.table(example$weights))))

# 29no09.2  Repeat with each normal pairing and matching policy ----
# Match genome terms alone, the other P94, or the control
# libraries in one adult collection. The latter reserves the
# opposite collection for the Bap1 H3K27me1 outcome.
assignments <- support <- failures <- balance <- pooled <- list()
for (group in populations) {
  d <- measurement_group(group)
  panel <- panels[[group]]
  key <- if (group=="sites") "landmark" else "id"
  stopifnot(identical(d[[key]],panel$records[[key]]),identical(d$chrom,panel$records$chrom))
  basic <- baseline_features(group,d)
  for (scale in normal_scales) {
    y <- panel$levels[[scale]]
    split_weights <- list()
    for (early in 1:2) for (late in 1:2) {
      choice <- age_quarters(y$normal,early,late)
      for (rule in normal_rules) {
        tag <- data.table(population=group,scale=scale,rule=rule,P12=early,P94=late,
            n_high=choice$n_high,n_low=choice$n_low,lower=choice$bounds[1L],upper=choice$bounds[2L])
        features <- quarter_design(basic,y,rule,3L-late)
        fit <- tryCatch(age_match(choice,features,y,early,late,rule),BalanceFailure=function(e)e)
        rejected <- inherits(fit,"BalanceFailure")
        assignments[[length(assignments)+1L]] <- list(tag=tag,positions=choice$i,case=choice$case,
               terms=colnames(features),weights=if (!rejected) fit$weights[choice$i,,drop=FALSE])
        if (rejected) {
          failures[[length(failures)+1L]] <- cbind(tag,why=conditionMessage(fit))
          next
        }
        support[[length(support)+1L]] <- cbind(tag,fit$summary)
        if (nrow(fit$diagnostic))
          balance[[length(balance)+1L]] <- cbind(tag,as.data.table(fit$diagnostic))
        split_weights[[rule]][[length(split_weights[[rule]])+1L]] <- fit$weights
      }
    }

    # 29no09.3  Pool only complete sets of four successful matches ----
    # An extreme match can rely heavily on a few sites. The
    # effective-size and maximum-weight checks occur before
    # pooling so that averaging cannot conceal this failure.
    for (rule in normal_rules) {
      valid <- split_weights[[rule]]
      cat(group,scale,rule,length(valid),"of four fits passed\n")
      if (length(valid)!=4L) next
      w <- Reduce("+",valid)/4
      stopifnot(max(abs(colSums(w)-1))<1e-9)
      age <- control_age(rule)
      held <- switch(age,P63="P78",P78="P63","both")
      label <- data.table(population=group,scale=scale,rule=rule,held_me1=held)
      pooled[[length(pooled)+1L]] <- list(label=label,key=d[[key]],w=w)
    }
  }
}
accepted <- rbindlist(support)
failed <- rbindlist(failures)
if (!nrow(failed)) failed <- data.table(population=character(),scale=character(),rule=character(),why=character())
stopifnot(nrow(accepted)+nrow(failed)==168L)
print(accepted[,.(supported=.N,smallest_ess=min(high_ess,low_ess)),by=.(population,scale)])
print(failed[,.(attempts=.N),by=.(population,scale,rule)])
write_precise(accepted,file.path(out,"normal_matched_support.tsv"))
write_precise(failed,file.path(out,"normal_matched_unsupported.tsv"))
write_precise(rbindlist(balance),file.path(out,"normal_covariate_balance.tsv.gz"))
saveRDS(assignments,file.path(out,"quarter_assignments.rds"))
saveRDS(pooled,file.path(out,"pooled_assignments.rds"))
cat("Saved",length(pooled),"complete four-way comparisons in",out,"\n")
