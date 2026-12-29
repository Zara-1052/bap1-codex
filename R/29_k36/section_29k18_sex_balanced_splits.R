# 29_k36/section_29k18_sex_balanced_splits.R
# Does the H3K36 contrast persist after separating animals by role across both marks?
# Unit    a summit assigned to a high or low arm in one of 36 sex-balanced splits or a sex-specific check
# Inputs  29d1 matching cohort, 29l0 paired assays, 29k17 event classes and 29c15 split roles
# Outputs 29_k36/tables/six/ independent assignments, pooled weights, covariate diagnostics and unsupported tests
# From research/R in mariner_env run
# Rscript 29_k36/section_29k18_sex_balanced_splits.R

library(data.table)
setDTthreads(1L)
source("29_coding/block_measurements.R")
source("29_joint/relative_acquisition.R")
source("29_k36/replicate_panels.R")
out <- "29_k36/tables/six"
definitions <- fread(file.path(out,"six_joint_members.tsv.gz"))
scopes <- c("all","training","holdout")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
pair_sets <- list(balanced=k36_roles(),
   males=list(list(selected=1:3,control=integer(),checked=4:6)),
   females=list(list(selected=4:6,control=integer(),checked=1:3)))
joint <- unique(definitions[rule=="reestimated" | selection=="all6",.(selection,rule)])
setorder(joint,selection,rule)

# 29k18.1  Rotate three roles together in the two H3K36 assays ----
# Assign one male and one female to selection, two other pairs to
# adjust for control levels and the final pairs to validate. In the
# sex-specific sensitivity, use one sex for selection and the other
# for validation. That check has no independent baseline adjustment.
print(pair_sets$balanced[1:2])
number_list <- function(x) paste(x,collapse=",")
measure_split <- function(step,slots,d,panels,selection,mark) {
  roles <- slots[[step]]
  pick <- roles$selected
  ctrl <- roles$control
  test <- roles$checked
  stopifnot(identical(sort(c(pick,ctrl,test)),1:6))
  a <- panels[[mark]]
  b <- panels[[setdiff(k36_marks,mark)]]
  change <- a[,2,]-a[,1,]
  other <- b[,2,]-b[,1,]
  x <- copy(d)
  x[,score:=ordered_mean(change[,pick])]
  if (length(ctrl)) {
    x[,baseline:=ordered_mean(a[,1,ctrl])]
    x[,other_baseline:=ordered_mean(b[,1,ctrl])]
  }
  arms <- outer_quarters(x,"score")
  design <- if (length(ctrl)) split_design(arms$d,"expression") else
              candidate_covariates(arms$d,"loc",paste0(mark,"_d"))
  fit <- tryCatch(overlap_weights(arms$high,design),BalanceFailure=function(e)e)
  label <- data.table(selection,mark,step=step-1L)
  if (inherits(fit,"BalanceFailure"))
    return(list(failed=cbind(label,data.table(reason=conditionMessage(fit)))))
  high <- low <- numeric(nrow(d))
  high[arms$rows] <- fit$high
  low[arms$rows] <- fit$low
  delta <- high-low
  readouts <- data.table(pick=number_list(pick),balance=number_list(ctrl),validation=number_list(test),
    n_upper=sum(arms$high),n_lower=sum(!arms$high),ess_upper=1/sum(high^2),ess_lower=1/sum(low^2),
    max_smd=max(abs(fit$balance$weighted_smd)),chosen=sum(delta*x$score),
    held=sum(delta*ordered_mean(change[,test])),other_held=sum(delta*ordered_mean(other[,test])),
    me3=sum(delta*x$me3_d),ac=sum(delta*x$ac_d),ub=sum(delta*x$ub_d),held_RNA=sum(delta*x$rna_test))
  list(stats=cbind(label,readouts),weights=cbind(high,low),
       assignment=data.table(i=arms$rows,upper=arms$high,high=fit$high,low=fit$low))
}

# 29k18.2  Average successful splits without changing site order ----
# Every arm sums to one. One summit can receive weight in both arms
# across splits if its estimated direction depends on the pairs used.
summary_rows <- failures <- comparisons <- list()
for (scope in scopes) {
  d <- joint_sites(scope)
  panels <- k36_panels(d,six=TRUE)
  d[,rna_start:=ordered_mean(panels$rna[,rna_fit])]
  d[,rna_test:=ordered_mean(panels$rna[,rna_held+7L]-panels$rna[,rna_held])]
  assignments <- pooled <- list()
  for (mark in k36_marks) {
    for (selection in names(pair_sets)) {
      slots <- pair_sets[[selection]]
      fits <- parallel::mclapply(seq_along(slots),measure_split,slots=slots,d=d,panels=panels,
               selection=selection,mark=mark,mc.cores=workers)
      bad <- which(!vapply(fits,is.list,TRUE))
      if (length(bad)) stop(scope,mark,selection," split ",bad[1L]," ",fits[[bad[1L]]])
      rejected <- rbindlist(lapply(fits,"[[","failed"))
      if (nrow(rejected)) failures[[length(failures)+1L]] <- cbind(data.table(scope),rejected)
      accepted <- Filter(function(x)!is.null(x$stats),fits)
      if (!length(accepted)) stop("No accepted splits in ",scope," ",mark," ",selection)
      name <- paste(mark,selection,sep="_")
      pooled[[name]] <- Reduce("+",lapply(accepted,"[[","weights"))/length(accepted)
      assignments[[name]] <- lapply(fits,"[[","assignment")
      values <- rbindlist(lapply(accepted,"[[","stats"))
      summary_rows[[length(summary_rows)+1L]] <- cbind(values,data.table(scope))
      cat(scope,name,nrow(values),"usable splits\n")
    }
  }

  # 29k18.3  Test the opposite corners of the joint response ----
  # The six-pair joint comparison uses both training rules. Use
  # only the re-estimated boundaries in the sex-specific matches.
  for (j in seq_len(nrow(joint))) {
    label <- joint[j]
    group <- definitions[selection==label$selection & rule==label$rule]
    group <- group[match(d$landmark,landmark)]
    stopifnot(identical(group$landmark,d$landmark))
    use <- group$upper | group$lower
    design <- candidate_covariates(d[use],"loc","e_me3_d")
    fit <- tryCatch(overlap_weights(group$upper[use],design),BalanceFailure=function(e)e)
    if (inherits(fit,"BalanceFailure")) {
      failures[[length(failures)+1L]] <- data.table(scope,selection=label$selection,
          mark=paste0("joint_",label$rule),step=0L,reason=conditionMessage(fit))
      next
    }
    values <- matrix(0,nrow(d),2L,dimnames=list(NULL,c("high","low")))
    values[use,] <- cbind(fit$high,fit$low)
    pooled[[paste("joint",label$selection,label$rule,sep="_")]] <- values
  }
  rows <- rbindlist(lapply(pooled,function(w) {
    stopifnot(all(abs(colSums(w)-1)<1e-12))
    data.table(landmark=d$landmark,high=w[,1],low=w[,2])
  }),idcol="contrast")
  comparisons[[scope]] <- rows
  saveRDS(list(landmark=d$landmark,arms=assignments),file.path(out,paste0("six_splits_",scope,".rds")))
}
support <- rbindlist(summary_rows)
weights <- rbindlist(comparisons,idcol="scope")
unsupported <- rbindlist(failures)
if (!ncol(unsupported)) unsupported <- data.table(scope=character(),selection=character(),mark=character(),
                                                  step=integer(),reason=character())
print(unsupported)
print(support[scope=="all",.(select=mean(chosen),validate=mean(held),alternate=mean(other_held),
                             me3=mean(me3),rna=mean(held_RNA)),by=.(mark,selection)])
saveRDS(weights,file.path(out,"six_weights.rds"))
write_precise(weights,file.path(out,"six_weights.tsv.gz"))
write_precise(support,file.path(out,"six_splits.tsv.gz"))
write_precise(unsupported,file.path(out,"six_unsupported.tsv"))
cat("Saved six-pair role assignments and pooled weights under",out,"\n")
