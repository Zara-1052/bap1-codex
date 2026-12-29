# 29_k36_context/section_29kc03_stratify.R
# Do the K36 quartiles remain comparable when both marks are high at P21?
# Unit    a gain site in a disjoint assignment of six H3K36me2 pairs
# Inputs  29kc01 P21 measurements, 29l0 K36 profiles and covariates, 29c15 assignment logic
# Outputs 29_k36_context/tables/ context classifications, weights, held separations and optimizer diagnostics
# From research/R in mariner_env run
# Rscript 29_k36_context/section_29kc03_stratify.R

library(data.table)
setDTthreads(1L)
source("29_k36_context/context_design.R")
out <- context_root
ref <- readRDS(file.path(out,"active_reference.rds"))
summits <- "29_polycomb/tables/rebalance"
d <- readRDS(file.path(summits,"d.rds"))
adult <- readRDS(file.path(summits,"arrays.rds"))
stopifnot(identical(d$landmark,ref$landmark),identical(d$landmark,adult$landmark))
definitions <- c("adj_joint","adj_k36","adj_k27","IP_joint")
plans <- k36_roles()

# 29kc03.1  Inspect all four arms in the first assignment ----
# Rank K36 response on pairs 1 and 4, balance the control
# baseline on 2 and 5, then check the difference on 3 and 6.
# Each assignment uses a common pair of cut points across
# contexts. Keep both lower and upper boundary ties.
example <- context_panel(d,ref,"adj","joint")
print(table(example$positive))
choice <- nominate_k36(example,adult$k,plans[[1L]])
print(choice$data[1:5,.(landmark,positive,P21_k36,P21_k27,score,baseline,validation)])
print(data.table(group=context_arms,n=tabulate(choice$group+1L,4L)))
fit <- context_fit(choice$data,choice$group,"matched")
print(crossprod(fit$weights,as.matrix(choice$data[,.(P21_k36,P21_k27,baseline,score,validation)])))

# 29kc03.2  Sweep the 36 possible allocations of animal pairs ----
# Match control activity, both ub and acetylation responses,
# sequence, gene annotations and K36 baseline across all arms.
# Constrain P21 levels and K36 dose only within the pairs of
# arms sharing the same context or K36 label respectively.
support <- groups <- checks <- first <- weights <- failures <- records <- list()
for (label in definitions) {
  definition_fields <- strsplit(label,"_",fixed=TRUE)[[1L]]
  panel <- context_panel(d,ref,definition_fields[1L],definition_fields[2L])
  pooled <- list(raw=list(),matched=list())
  for (j in seq_along(plans)) {
    plan <- plans[[j]]
    assignment <- nominate_k36(panel,adult$k,plan)
    x <- assignment$data
    g <- assignment$group
    stopifnot(all((g>=2L)==panel$positive[assignment$positions]),
              identical(sort(unlist(plan,use.names=FALSE)),1:6))
    if (j==1L)
      first[[label]] <- cbind(x[,.(landmark,chrom,score,baseline,validation,P21_k36,P21_k27)],
                             assignment=context_arms[g+1L],definition=label)
    for (rule in c("raw","matched")) {
      id <- data.table(definition=label,method=rule,split=j-1L)
      stamp <- cbind(id,assigned=numbers(plan$selected),baseline_ids=numbers(plan$control),
                     checked=numbers(plan$checked),p25=assignment$lo,p75=assignment$hi)
      fit <- tryCatch(context_fit(x,g,rule),NoSupport=function(e)e)
      rejected <- inherits(fit,"NoSupport")
      records[[length(records)+1L]] <- cbind(id,position=assignment$positions,group=g,
                           mass=if (rejected) NA_real_ else rowSums(fit$weights))
      if (rejected) {
        failures[[length(failures)+1L]] <- cbind(stamp,reason=conditionMessage(fit))
        next
      }
      w <- matrix(0,nrow(panel),4L,dimnames=list(NULL,context_arms))
      w[assignment$positions,] <- fit$weights
      pooled[[rule]][[j]] <- w
      support[[length(support)+1L]] <- cbind(stamp,as.data.table(fit$status))
      avg <- crossprod(fit$weights,as.matrix(x[,..features]))
      groups[[length(groups)+1L]] <- cbind(stamp,group=context_arms,raw_n=tabulate(g+1L,4L),
                                     ess=1/colSums(w^2),as.data.table(avg))
      held <- avg[2L,"validation"]-avg[1L,"validation"]
      high <- avg[4L,"validation"]-avg[3L,"validation"]
      checks[[length(checks)+1L]] <- cbind(stamp,rest=held,above=high,gap=high-held)
    }
  }

  # 29kc03.3  Pool masses only when *all* rotations have support ----
  for (rule in names(pooled)) {
    active <- Filter(Negate(is.null),pooled[[rule]])
    cat(label,rule,length(active),"of",length(plans),"passed\n")
    if (length(active)!=length(plans)) next
    w <- Reduce("+",active)/length(active)
    stopifnot(max(abs(colSums(w)-1))<1e-9)
    weights[[length(weights)+1L]] <- cbind(as.data.table(w),definition=label,method=rule,landmark=d$landmark)
  }
}
unsupported <- rbindlist(failures)
if (!nrow(unsupported))
  unsupported <- data.table(definition=character(),method=character(),split=integer(),reason=character())
prefix <- file.path(out,"k36_overlap_")
write_precise(rbindlist(support,fill=TRUE),paste0(prefix,"support.tsv"))
write_precise(rbindlist(groups),paste0(prefix,"groups.tsv.gz"))
write_precise(rbindlist(checks),paste0(prefix,"held.tsv"))
write_precise(rbindlist(first),paste0(prefix,"first.tsv.gz"))
write_precise(unsupported,paste0(prefix,"unsupported.tsv"))
write_precise(rbindlist(weights),paste0(prefix,"weights.tsv.gz"))
saveRDS(rbindlist(records),file.path(out,"assignment_history.rds"))
cat("Saved",length(support),"fitted assignments in",out,"\n")
