# 29_ub_dependence/section_29x05_small_changes.R
# Does the K36 comparison persist where the measured H2AK119ub change is small?
# Unit    a control-active acetylation summit in each ub selection and K36 split
# Inputs  29x01 local, near and K36 arrays and the 29x03 balancing rules
# Outputs 29_ub_dependence/tables/ flat selection masks, weights, validation measurements and all support checks
# From research/R in mariner_env run
# Rscript 29_ub_dependence/section_29x05_small_changes.R

library(data.table)
setDTthreads(1L)
source("29_ub_dependence/held_ub.R")
out <- exposure_root
model <- readRDS(file.path(out,"flat_measurements.rds"))
terms <- c("score","validation","ub_d","n_ub_d","checked","n_checked","check_c","n_check_c",
          "ub_c","n_ub_c","ac_d","n_ac_d","baseline","hidden","me3_c","e_me3_c")
minimum_gain <- .20

# 29x05.1  Classify by ub response using only the selected three pairs ----
# Split 0 selects preparations 1, 3 and 5. Verify that
# precisely the complementary 2, 4 and 6 remain available.
print(ub_roles)
example <- assign_ub(model,c(1L,3L,5L),c(2L,4L,6L),FALSE)
print(example[1:5,.(landmark,ub_d,checked,ub_c,check_c)])
print(ub_definitions)

# 29x05.2  Compare two definitions of a small change and two starting levels ----
# In the split design use all 36 K36 selections within each
# ub partition. Other definitions use all six K36 pairs at once.
decisions <- list()
for (phase in c("all",as.character(0:7))) {
  split <- phase!="all"
  rules <- if (split) ub_definitions[method=="split"] else ub_definitions[method!="split"]
  folds <- if (split) ub_roles[fold==as.integer(phase)] else ub_roles
  plans <- if (split) k36_roles() else list(all_pairs)
  weights <- checks <- means <- diagnostics <- failures <- validation <- individuals <- list()
  for (i in seq_len(nrow(folds))) {
    fold <- folds[i]
    selected <- as.integer(unlist(fold[,.(first,second,third)]))
    held <- setdiff(1:6,selected)
    for (j in seq_len(nrow(rules))) {
      rule <- rules[j]
      d <- assign_ub(model,selected,held,rule$pooled)
      rise <- d$ub_d>=minimum_gain
      small <- abs(d$ub_d)<=rule$halfwidth
      stopifnot(!any(rise & small))
      index <- which(rise | small)
      local <- d[index]
      local[,positive:=rise[index]]
      tag <- data.table(fold=fold$fold,method=rule$method,assignment=numbers(selected),verification=numbers(held))
      decisions[[length(decisions)+1L]] <- cbind(tag,d[,.(landmark,ub_d,checked)],rise=rise,small=small)
      counts <- data.table(eligible=nrow(d),gain=sum(rise),flat=sum(small),excluded=sum(!(rise|small)),
                       halfwidth=rule$halfwidth,minimum_gain=minimum_gain,pooled=rule$pooled)
      w <- matrix(0,nrow(d),4L,dimnames=list(d$landmark,four))
      supported <- 0L

      # 29x05.3  Use K36 extremes within the newly selected population ----
      # Keep both the local index used to compute quartiles and
      # the corresponding row of the 18,384-summit universe.
      for (k in seq_along(plans)) {
        plan <- plans[[k]]
        choice <- nominate_k36(local,model$k[index,,,drop=FALSE],plan)
        stamp <- cbind(tag,partition=k-1L)
        identity <- cbind(stamp,counts,n=nrow(choice$data),p25=choice$lo,p75=choice$hi,
                  k36_assign=numbers(plan$selected),k36_baseline=numbers(plan$control),
                  k36_check=numbers(plan$checked))
        fit <- tryCatch(exposure_fit(choice,rule$method),NoSupport=function(e)e)
        ids <- index[choice$positions]
        individuals[[length(individuals)+1L]] <- cbind(stamp,rotation_data(choice,fit),row=ids)
        if (inherits(fit,"NoSupport")) {
          failures[[length(failures)+1L]] <- cbind(identity,reason=conditionMessage(fit))
          next
        }
        diagnostics[[length(diagnostics)+1L]] <- cbind(identity,arm_support(fit,choice))
        means[[length(means)+1L]] <- cbind(stamp,arm_moments(fit,choice$data,terms,flat=TRUE))
        if (nrow(fit$constraints)) checks[[length(checks)+1L]] <- cbind(stamp,as.data.table(fit$constraints))
        w[ids,] <- w[ids,]+fit$weights
        supported <- supported+1L
      }

      # 29x05.4  Keep the held ub preparations out of the fit ----
      if (!supported) next
      w <- w/supported
      stopifnot(max(abs(colSums(w)-1))<1e-8,all(w[!small,1:2]==0),all(w[!rise,3:4]==0))
      keep <- which(rowSums(w)>0)
      weights[[length(weights)+1L]] <- cbind(as.data.table(w[keep,]),tag,landmark=d$landmark[keep],
                  supported=supported,fold_n=length(plans),change=d$ub_d[keep],held_change=d$checked[keep])
      validation[[length(validation)+1L]] <- held_readout(w,model$u$local,held,tag)
      cat(fold$fold,rule$method,supported,"supported of",length(plans),"K36 definitions\n")
    }
  }
  prefix <- file.path(out,paste0("flat_",phase,"_"))
  failed <- rbindlist(failures,fill=TRUE)
  if (!nrow(failed)) failed <- data.table(fold=integer(),method=character(),partition=integer(),reason=character())
  write_precise(failed,paste0(prefix,"unsupported.tsv"))
  write_precise(rbindlist(diagnostics,fill=TRUE),paste0(prefix,"support.tsv"))
  write_precise(rbindlist(means),paste0(prefix,"means.tsv.gz"))
  write_precise(rbindlist(checks),paste0(prefix,"balance.tsv.gz"))
  write_precise(rbindlist(weights),paste0(prefix,"weights.tsv.gz"))
  write_precise(rbindlist(validation),paste0(prefix,"validation.tsv"))
  saveRDS(rbindlist(individuals),paste0(prefix,"individual.rds"))
}
saveRDS(rbindlist(decisions),file.path(out,"ub_decisions.rds"))
cat("Saved the full set of independent exposure choices in",out,"\n")
