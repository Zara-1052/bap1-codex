# 29_timing/section_29h02_k36_groups.R
# Which summits consistently gain or lose more adult H3K36me2 before adjusting the age comparison?
# Unit    a summit in the upper or lower quarter of one balanced pair rotation
# Inputs  29h01 population keys, K36 data and calibration fields and the six-pair role assignments
# Outputs 29_timing/tables/ exact split assignments, pooled weights, support and control differences
# From research/R in mariner_env run
# Rscript 29_timing/section_29h02_k36_groups.R

library(data.table)
setDTthreads(1L)
source("29_timing/age_panels.R")
out <- timing_root
d <- timing_cohort()
membership <- fread(file.path(out,"timing_populations.tsv.gz"))
assays <- readRDS(file.path(out,"timing_k36.rds"))
plans <- k36_roles()
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
rules <- c("base","early_marks","RNA","balance_A","balance_B","balance_all")
readouts <- c(adult_ub="ub_d",adult_ac="ac_d",early_ub="e_ub_d",early_ac="e_ac_d",early_A="A_diff",
    early_B="B_diff",adult_K27="me3_d",early_K27="e_me3_d",rna_held="rna_held")

# 29h02.1  Reuse the same animal assignment for both K36 antibodies ----
# One male and one female pair rank the sites. Disjoint pairs supply
# control measurements, then validation. The primary design uses
# neither P12 H3K27me3 quantity. The last three adjustments deliberately
# add one or both P12 library halves and require separate interpretation.
print(plans[[1L]])
print(head(membership))
label <- function(i) paste(i,collapse=",")
fit_rotation <- function(index,d,a,b,group,rule) {
  roles <- plans[[index]]
  pick <- roles$selected
  control <- roles$control
  validation <- roles$checked
  stopifnot(identical(sort(c(pick,control,validation)),1:6))
  x <- copy(d)
  change <- a[,2,]-a[,1,]
  other <- b[,2,]-b[,1,]
  x[,score:=ordered_mean(change[,pick])]
  x[,k36_baseline:=ordered_mean(a[,1,control])]
  x[,tri_baseline:=ordered_mean(b[,1,control])]
  arms <- outer_quarters(x,"score")
  design <- timing_design(arms$d,rule)
  id <- data.table(population=group,rule,split=index-1L,assignment=label(pick),
           baseline=label(control),validation=label(validation))
  fit <- tryCatch(overlap_weights(arms$high,design),BalanceFailure=function(e)e)
  if (inherits(fit,"BalanceFailure"))
    return(list(failed=cbind(id,data.table(reason=conditionMessage(fit)))))
  upper <- lower <- numeric(nrow(x))
  upper[arms$rows] <- fit$high
  lower[arms$rows] <- fit$low
  difference <- upper-lower
  terms <- as.matrix(x[,readouts,with=FALSE])
  # Preserve the original dot product. Missing RNA in a broad-panel
  # row leaves the broad RNA contrast missing even at zero weight.
  measured <- as.data.table(crossprod(difference,terms))
  setnames(measured,names(readouts))
  support <- data.table(upper=sum(arms$high),lower=sum(!arms$high),cut_lo=arms$lower,cut_hi=arms$upper,
       ess_upper=1/sum(upper^2),ess_lower=1/sum(lower^2),max_smd=max(abs(fit$balance$weighted_smd)),
       picked_k36=sum(difference*x$score),validation_k36=sum(difference*ordered_mean(change[,validation])),
       validation_tri=sum(difference*ordered_mean(other[,validation])))
  list(details=cbind(id,support,measured),assignment=data.table(index=arms$rows,upper=arms$high,
       high=fit$high,low=fit$low),weights=cbind(upper,lower))
}

# 29h02.2  Pool each arm across accepted rotations at fixed site IDs ----
details <- failed <- pooled <- assignments <- list()
for (group in unique(membership$population)) {
  sample <- membership[population==group]
  x <- d[sample$index]
  stopifnot(identical(x$landmark,sample$landmark))
  a <- assays$k36me2[sample$index,,,drop=FALSE]
  b <- assays$k36me3[sample$index,,,drop=FALSE]
  comparisons <- if (group=="primary") rules else "base"
  for (rule in comparisons) {
    fits <- parallel::mclapply(seq_along(plans),fit_rotation,d=x,a=a,b=b,group=group,rule=rule,mc.cores=workers)
    bad <- which(!vapply(fits,is.list,TRUE))
    if (length(bad)) stop(group," ",rule," ",bad[1L]," ",fits[[bad[1L]]])
    accepted <- Filter(function(res)!is.null(res$details),fits)
    if (!length(accepted)) stop("No supported rotations for ",group," ",rule)
    key <- paste(group,rule,sep="_")
    details[[key]] <- rbindlist(lapply(accepted,"[[","details"))
    failed[[key]] <- rbindlist(lapply(fits,"[[","failed"))
    w <- Reduce("+",lapply(accepted,"[[","weights"))/length(accepted)
    stopifnot(all(w>=0),all(abs(colSums(w)-1)<1e-12))
    pooled[[key]] <- data.table(population=group,rule,landmark=x$landmark,upper=w[,1],lower=w[,2])
    assignments[[key]] <- lapply(fits,"[[","assignment")
    cat(group,rule,nrow(x),"sites,",length(accepted),"supported rotations\n")
  }
}
profiles <- rbindlist(pooled)
rotations <- rbindlist(details)
rejected <- rbindlist(failed)
if (!ncol(rejected)) rejected <- data.table(population=character(),rule=character(),split=integer(),
     assignment=character(),baseline=character(),validation=character(),reason=character())
numeric <- names(rotations)[vapply(rotations,is.numeric,TRUE)]
summary <- rotations[,lapply(.SD,mean),by=.(population,rule),.SDcols=numeric]
print(summary[,.(population,rule,validation_k36,early_K27,adult_K27,early_ub,early_ac,rna_held)])
saveRDS(assignments,file.path(out,"timing_assignments.rds"))
write_precise(profiles,file.path(out,"timing_weights.tsv.gz"))
write_precise(rotations,file.path(out,"timing_split.tsv.gz"))
write_precise(summary,file.path(out,"timing_support.tsv"))
write_precise(rejected,file.path(out,"timing_unsupported.tsv"))
cat("Saved timing comparisons in",out,"\n")
