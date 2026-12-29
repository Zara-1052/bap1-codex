# 61_state_mixture/direct_age.R
# Direct within-program age contrasts and their normal reference readouts.
age_comparisons <- list(P04P07diff=list(c("P04diff","P07diff"),"P14diff"),
  P04diff=list("P04diff","P14diff"),P07diff=list("P07diff","P14diff"),
  P04vsP07=list("P04diff","P07diff"),P04P07mat=list(c("P04mat","P07mat"),"P14mat"))
age_variants <- data.frame(rule=c("main","floor1","tails10","tails33","no_sum"),
  floor=c(.25,1,.25,.25,.25),fraction=c(.2,.2,.1,1/3,.2),total=c(TRUE,TRUE,TRUE,TRUE,FALSE))

# Compare the extreme tails while balancing everything outside the two
# focal programs. Optionally require equal total signal and its logarithm.
direct_weights <- function(profile,technical,ctrl,i,j,early,late,total=TRUE) {
  remaining <- setdiff(state_names,c(early,late))
  ids <- c(i,j)
  d <- profile[ids,,drop=FALSE]
  intended <- cbind(d[,remaining],
    log_adult=array_from_file(np_balance$log2(array(d[,"P63mat"]+age_offset))),technical[ids,])
  if (total) {
    combined <- profile_mean(d,early)+profile_mean(d,late)
    intended <- cbind(intended,total=combined,
      log_total=array_from_file(np_balance$log(array(combined+age_offset))))
  }
  if (!is.null(ctrl)) {
    intended <- cbind(intended,control=ctrl[ids],
      log_control=array_from_file(np_balance$log(array(ctrl[ids]+age_offset))))
  }
  balance_profiles(intended[seq_along(i),],intended[length(i)+seq_along(j),],"overlap")
}

# Normal contrast shifts are relative to P63 granule cells except for
# direct, which subtracts the two age-group log ratios. A known exchange
# with either group makes a separate prediction for the laboratory ratio.
direct_profile <- function(profile,i,j,wa,wb,early,late) {
  a <- weighted_profile(wa,profile[i,])
  b <- weighted_profile(wb,profile[j,])
  ratio <- log2(a/b)
  first <- log2(mean(a[early])/mean(b[early]))
  second <- log2(mean(a[late])/mean(b[late]))
  other <- setdiff(state_names,c(early,late))
  other_gc <- setdiff(granule_states,c(early,late))
  summary <- data.frame(early_shift=first-ratio["P63mat"],late_shift=second-ratio["P63mat"],
    direct=first-second,span_other=diff(range(ratio[other])),
    span_other_gc=diff(range(ratio[other_gc])),row.names=NULL)
  groups <- list(early=early,late=late)
  for (period in names(groups)) {
    x <- mean(a[groups[[period]]])/a["P63mat"]-1
    y <- mean(b[groups[[period]]])/b["P63mat"]-1
    for (percent in c(2,5,10,20)) {
      fraction <- percent/100
      summary[[paste0(period,percent)]] <- log2((1+fraction*x)/(1+fraction*y))
    }
  }
  list(summary=summary,signal=data.frame(state=names(a),a=a,b=b,ratio=ratio,row.names=NULL))
}

# List the intended analyses explicitly. Alternative floors and tail
# sizes apply to the primary differentiating contrast on all distant sites.
direct_plans <- function(masks) {
  results <- list()
  for (name in names(age_comparisons)) for (region in names(masks)) {
    if (name!="P04P07diff" && !region %in% c("main","distal")) next
    variants <- if (name=="P04P07diff" && region=="main") age_variants else age_variants[1,]
    for (k in seq_len(nrow(variants))) {
      train_control <- name=="P04P07diff" && region %in% c("main","distal") && variants$rule[k]=="main"
      study <- if (train_control) age_training else age_training[1,]
      results[[length(results)+1L]] <- data.frame(group=name,region=region,variants[k,],study,row.names=NULL)
    }
  }
  do.call(rbind,results)
}
