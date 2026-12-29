# 29_sides/side_selection.R
# A positive score nominates the right segment. Keep a separate
# column of mass for each possible nomination. Replicate splits
# may disagree at the same summit.
source("29_sides/flank_panels.R")
side_drivers <- c("k36me2","P21","P7","P21mP7","P21mP7_IP","P21mP7_input")

# Take the log after averaging tiles, before taking differences.
# Only selection pairs nominate a side. Disjoint controls measure
# baseline asymmetry. Validation pairs measure the held contrast.
k36_splits <- function(panel) {
  delta <- signal_log(panel[,"right",])-signal_log(panel[,"left",])
  baseline <- delta[,1:6]
  response <- delta[,7:12]-baseline
  roles <- k36_roles()
  lapply(seq_along(roles),function(i) {
    a <- roles[[i]]
    list(split=i-1L,score=rowMeans(response[,a$selected]),
         control=rowMeans(baseline[,a$control]),verify=rowMeans(response[,a$checked]))
  })
}
developmental_splits <- function(d,band,driver) {
  halves <- side_field(band,paste0(driver,c("_A","_B")))
  list(list(split=0L,score=d[[halves[1L]]],verify=d[[halves[2L]]]),
       list(split=1L,score=d[[halves[2L]]],verify=d[[halves[1L]]]))
}

# In a given split take the requested fraction with greatest absolute
# asymmetry. A tie at the boundary enters on both sides. A tied pair
# of flanks has no orientation and never enters.
nominate_flanks <- function(d,driver,band,model,fraction,split,
                            terms=local_fields,extra=character()) {
  score <- split$score
  stopifnot(all(is.finite(score+split$verify)))
  cut <- as.numeric(quantile(abs(score),1-fraction,type=7))
  use <- which(abs(score)>=cut & score!=0)
  right <- score[use]>0
  if (model=="unadjusted") terms <- character()
  if (model=="extended") terms <- c(terms,early_fields)
  terms <- c(terms,extra)
  columns <- side_field(band,terms)
  if (length(terms)) {
    design <- as.matrix(d[use,..columns])
    colnames(design) <- terms
  } else design <- matrix(numeric(),length(use),0L)
  if (model!="unadjusted" && !is.null(split$control))
    design <- cbind(design,K36control=split$control[use])
  key <- data.table(driver=driver,region=band,model=model,frac=fraction,split=split$split,
                    n_sites=nrow(d),used=length(use),right=sum(right),cut=cut)
  fit <- tryCatch(overlap_weights(right,design),BalanceFailure=function(e)e)
  keep <- list(index=use,right=right,columns=colnames(design),
               score=score[use],verify=split$verify[use])
  if (inherits(fit,"BalanceFailure")) {
    key[,c("supported","reason"):=list(FALSE,conditionMessage(fit))]
    return(list(audit=key,pick=keep))
  }
  # Normalize each arm separately to half of total mass. On the
  # nominated side the difference from the opposite side equals
  # right minus left for right choices and left minus right otherwise.
  weight <- matrix(0,nrow(d),2L,dimnames=list(d$landmark,directions))
  weight[use,] <- cbind(fit$low,fit$high)/2
  signed <- weight[,2L]-weight[,1L]
  keep$weight <- fit$high+fit$low
  contrast <- function(field) sum(signed*d[[side_field(band,field)]])
  diagnostic <- data.table(supported=TRUE,ess_left=1/sum(fit$low^2),ess_right=1/sum(fit$high^2),
      max_abs_smd=max(c(0,abs(fit$balance$weighted_smd))),score=sum(signed*score),
      holdout=sum(signed*split$verify),ub=contrast("ub_d"),ac=contrast("ac_d"),
      gc=contrast("gc"),early=contrast("e_me3_d"),adult=contrast("me3_d"))
  list(audit=cbind(key,diagnostic),pick=keep,weight=weight)
}

# Each supported allocation of the animals has equal weight, even
# if one allocation nominates slightly more summits than another.
side_comparison <- function(d,driver,band,model,fraction,splits,
                            terms=local_fields,extra=character()) {
  fits <- lapply(splits,function(split)
    nominate_flanks(d,driver,band,model,fraction,split,terms,extra))
  audit <- rbindlist(lapply(fits,"[[","audit"),fill=TRUE)
  picks <- lapply(fits,"[[","pick")
  valid <- Filter(Negate(is.null),lapply(fits,"[[","weight"))
  if (!length(valid)) return(list(audit=audit,picks=picks))
  w <- Reduce("+",valid)/length(valid)
  stopifnot(all(abs(colSums(w)-.5)<1e-10))
  weights <- data.table(driver=driver,region=band,model=model,frac=fraction,landmark=d$landmark,
                        left=w[,1L],right=w[,2L])
  list(audit=audit,picks=picks,weights=weights)
}
# Save the model-specific eligible roster, original fit order,
# selected indices within that roster and split-specific masses.
save_orientations <- function(results,prefix) {
  support <- rbindlist(lapply(results,"[[","audit"),fill=TRUE)
  weights <- rbindlist(lapply(results,"[[","weights"))
  audit <- lapply(results,function(fit)list(landmark=fit$weights$landmark,picks=fit$picks))
  write_precise(support,file.path(side_root,paste0(prefix,"_support.tsv.gz")))
  write_precise(weights,file.path(side_root,paste0(prefix,"_weights.tsv.gz")))
  saveRDS(audit,file.path(side_root,paste0(prefix,"_assignments.rds")))
  cat("Saved",nrow(support),"fits and",nrow(weights),"pooled assignments in",side_root,"\n")
  list(support=support,weights=weights)
}
