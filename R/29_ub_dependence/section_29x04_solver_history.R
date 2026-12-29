# 29_ub_dependence/section_29x04_solver_history.R
# How much did numerical refinement change the supported primary contrasts?
# Unit    one primary ub-by-K36 assignment before and after balancing refinement
# Inputs  29x01 original measurements and 29x03 refined fits
# Outputs 29_ub_dependence/tables/first/ primary BFGS weights, controls and effect changes
# From research/R in mariner_env run
# Rscript 29_ub_dependence/section_29x04_solver_history.R

library(data.table)
setDTthreads(1L)
source("29_ub_dependence/exposure_fit.R")
out <- file.path(exposure_root,"first")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
model <- readRDS(file.path(exposure_root,"primary_measurements.rds"))
current <- fread(file.path(exposure_root,"cross_primary_weights.tsv.gz"),dec=".")
methods <- c("raw","baseline","matched")
terms <- c(shared,acetylation,within_ub,within_k36,"validation")

# 29x04.1  Stop at the initial optimizer, omitting only the refinement ----
# R optim and the earlier SciPy solver can stop at slightly
# different residuals. Keep every mass and original constraint.
plans <- list(all=list(all_pairs),split=k36_roles())
diagnostics <- means <- checks <- collected <- assignments <- list()
for (definition in names(plans)) {
  active <- plans[[definition]]
  for (method in methods) {
    fits <- list()
    for (i in seq_along(active)) {
      plan <- active[[i]]
      choice <- nominate_k36(model$d,model$k,plan)
      fit <- exposure_fit(choice,method,first=TRUE)
      key <- data.table(panel="primary",definition,method,split=i-1L)
      assignments[[length(assignments)+1L]] <- cbind(key,rotation_data(choice,fit))
      stamp <- cbind(key,source=numbers(plan$selected),anchors=nrow(model$d),n=nrow(choice$data),
             lower=choice$lo,upper=choice$hi,control=numbers(plan$control),held=numbers(plan$checked))
      diagnostics[[length(diagnostics)+1L]] <- cbind(stamp,arm_support(fit,choice))
      means[[length(means)+1L]] <- cbind(key,arm_moments(fit,choice$data,terms))
      if (nrow(fit$constraints)) checks[[length(checks)+1L]] <- cbind(key,as.data.table(fit$constraints))
      w <- matrix(0,nrow(model$d),4L,dimnames=list(model$d$landmark,four))
      w[choice$positions,] <- fit$weights
      fits[[i]] <- w
    }
    w <- Reduce("+",fits)/length(fits)
    collected[[length(collected)+1L]] <- cbind(as.data.table(w),panel="primary",definition=definition,
             method=method,usable_splits=length(fits),model$d[,.(landmark,chrom,center,positive)])
  }
}

# 29x04.2  Match by identifiers rather than an inherited dataframe index ----
# The earlier outcomes program stopped on a retained row index
# despite the locations being in order. Show both the original
# offset and the restarted within-group row number.
earlier <- rbindlist(collected)
key <- c("panel","method","definition","landmark")
j <- current[earlier,on=key,which=TRUE]
stopifnot(!anyNA(j),!anyDuplicated(j),identical(earlier$center,current$center[j]))
before <- as.matrix(earlier[,..four])
after <- as.matrix(current[j,..four])
gap <- abs(before-after)
comparison <- earlier[,.(panel,method,definition,landmark,inherited=.I-1L)]
comparison[,row:=seq_len(.N)-1L,by=.(definition,method)]
comparison[,weight_gap:=apply(gap,1L,max)]
comparison[,support_changed:=rowSums((before>0)!=(after>0))>0L]
print(comparison[,.(n=.N,old_index_diff=sum(inherited!=row),max_weight_gap=max(weight_gap),
                     membership_changes=sum(support_changed)),by=.(definition,method)])
prefix <- file.path(out,"cross_primary_")
write_precise(rbindlist(diagnostics,fill=TRUE),paste0(prefix,"support.tsv"))
write_precise(rbindlist(means),paste0(prefix,"means.tsv.gz"))
write_precise(rbindlist(checks),paste0(prefix,"balance.tsv.gz"))
write_precise(earlier,paste0(prefix,"weights.tsv.gz"))
write_precise(comparison,file.path(out,"solver_changes.tsv.gz"))
saveRDS(rbindlist(assignments),paste0(prefix,"individual.rds"))
cat("Saved the earlier numerical design in",out,"\n")
