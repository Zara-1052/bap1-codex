# 29_ub_dependence/section_29x03_called_response.R
# Is the K36 contrast comparable at sites with and without a called H2AK119ub increase?
# Unit    one K36 quartile assignment at each H2AK119ub, acetylation or accessibility summit
# Inputs  29x01 measurements, 29l2 four-arm optimizer and 29c15 balanced sample roles
# Outputs 29_ub_dependence/tables/ cross support, failures, weight matrices and all selection decisions
# From research/R in mariner_env run
# Rscript 29_ub_dependence/section_29x03_called_response.R

library(data.table)
setDTthreads(1L)
source("29_ub_dependence/exposure_fit.R")
out <- exposure_root
cohorts <- setdiff(names(labels),"flat")
methods <- c("raw","baseline","matched")
terms <- c(shared,acetylation,within_ub,within_k36,"validation")

# 29x03.1  Rank K36 change across both ub groups together ----
# Use only the extreme quarters. The ubiquitylation group
# is fixed by 29x01. First use every K36 pair to inspect the
# arms and demonstrate balancing on a single binary feature.
example <- readRDS(file.path(out,"primary_measurements.rds"))
choice <- nominate_k36(example$d,example$k,all_pairs)
print(data.table(arm=four,n=tabulate(choice$group+1L,4L)))
print(direct_test(choice$data,choice$group))
fit <- exposure_fit(choice,"matched")
print(arm_moments(fit,choice$data,c("score","ub_d","ac_d","hidden")))

# 29x03.2  Repeat the 36 K36 assignments for the two ub panels ----
# Match the K36 mean and mean square across ub classes
# within a K36 level. Match ub response at both widths across
# K36 groups at each ub level. Assess support before pooling.
for (panel in cohorts) {
  model <- readRDS(file.path(out,paste0(panel,"_measurements.rds")))
  d <- model$d
  plans <- list(all=list(all_pairs))
  if (panel %in% c("primary","amount")) plans$split <- k36_roles()
  checks <- diagnostics <- means <- failed <- weights <- assignments <- list()
  for (definition in names(plans)) {
    active <- plans[[definition]]
    collected <- list()
    for (j in seq_along(active)) {
      plan <- active[[j]]
      choice <- nominate_k36(d,model$k,plan)
      if (definition=="all") print(direct_test(choice$data,choice$group))
      for (method in methods) {
        stamp <- data.table(panel,method,definition,split=j-1L)
        identity <- cbind(stamp,source=numbers(plan$selected),anchors=nrow(d),n=nrow(choice$data),
                       lower=choice$lo,upper=choice$hi)
        if (definition=="split") identity[,c("control","held"):=list(numbers(plan$control),numbers(plan$checked))]
        fit <- tryCatch(exposure_fit(choice,method),NoSupport=function(e)e)
        assignments[[length(assignments)+1L]] <- cbind(stamp,rotation_data(choice,fit))
        if (inherits(fit,"NoSupport")) {
          failed[[length(failed)+1L]] <- cbind(identity,reason=conditionMessage(fit))
          next
        }
        diagnostics[[length(diagnostics)+1L]] <- cbind(identity,arm_support(fit,choice))
        if (nrow(fit$constraints)) checks[[length(checks)+1L]] <- cbind(stamp,as.data.table(fit$constraints))
        means[[length(means)+1L]] <- cbind(stamp,arm_moments(fit,choice$data,terms))
        w <- matrix(0,nrow(d),4L,dimnames=list(d$landmark,four))
        w[choice$positions,] <- fit$weights
        collected[[method]][[length(collected[[method]])+1L]] <- w
      }
    }

    # 29x03.3  Pool supported splits before assessing outcomes ----
    # The effective sample size criterion is ten in each arm.
    # An unsupported assignment cannot contribute any mass.
    for (method in names(collected)) {
      selected <- collected[[method]]
      w <- Reduce("+",selected)/length(selected)
      stopifnot(max(abs(colSums(w)-1))<1e-8,all(w[d$positive,1:2]==0),all(w[!d$positive,3:4]==0))
      weights[[length(weights)+1L]] <- cbind(as.data.table(w),panel=panel,method=method,definition=definition,
              usable_splits=length(selected),d[,.(landmark,chrom,center,positive)])
    }
    cat(panel,definition,length(diagnostics),"accepted and",length(failed),"unsupported\n")
  }
  failures <- rbindlist(failed,fill=TRUE)
  if (!nrow(failures)) failures <- data.table(panel=character(),method=character(),definition=character(),
               split=integer(),reason=character())
  prefix <- file.path(out,paste0("cross_",panel,"_"))
  write_precise(rbindlist(diagnostics,fill=TRUE),paste0(prefix,"support.tsv"))
  write_precise(rbindlist(means),paste0(prefix,"means.tsv.gz"))
  write_precise(rbindlist(checks),paste0(prefix,"balance.tsv.gz"))
  write_precise(rbindlist(weights),paste0(prefix,"weights.tsv.gz"))
  write_precise(failures,paste0(prefix,"unsupported.tsv"))
  saveRDS(rbindlist(assignments),paste0(prefix,"individual.rds"))
}
cat("Saved all five definitions in",out,"\n")
