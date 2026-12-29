# 29_visibility/k36_scales.R
# Compare relative dosage, within-library ranks and log signal
# without an offset. Selection, baseline and confirmation use
# mutually disjoint pairs. The standard design is shared with
# 29h02 for summits and 29s02 for oriented flanks.
source("29_marker_signals/marker_measurements.R")
source("29_visibility/fragment_visibility.R")
scale_fields <- c("region","population","driver","baseline")

# For sides, stack left and right positions in each library
# before ranking. A rank transform thus keeps the two sides
# directly comparable. Rescaling is a diagnostic only.
k36_transform <- function(x) {
  sizes <- dim(x)
  y <- matrix(x,ncol=12L)
  stopifnot(tail(sizes,1L)==12L,min(y)>=0,all(is.finite(y)))
  ranks <- function(m) (apply(m,2L,rank,ties.method="average")-.5)/nrow(m)
  factor <- 2^seq(-1,1,length.out=12L)
  alt <- sweep(y,2L,factor,"*")
  r <- ranks(y)
  stopifnot(all(ranks(alt)==r))
  versions <- list(usual=historical_log(x+1),rank=array(r,sizes))
  if (min(x)>0) {
    change <- historical_log(alt)-historical_log(y)
    stopifnot(max(apply(change,2L,sd))<1e-9)
    versions$pure_log <- historical_log(x)
  }
  if (length(sizes)==3L) versions <- lapply(versions,function(v)v[,2L,]-v[,1L,])
  versions
}

# Compute response as mutant minus control. Round only the two
# differences derived from percentile ranks to twelve decimals
# before identifying threshold ties. The baseline stays unrounded.
scale_evidence <- function(values,plan,label) {
  ctrl <- values[,1:6]
  response <- values[,7:12]-ctrl
  a <- rowMeans(response[,plan$selected])
  b <- rowMeans(response[,plan$checked])
  if (label=="rank") {
    a <- round(a*1e12)/1e12
    b <- round(b*1e12)/1e12
  }
  list(score=a,control=rowMeans(ctrl[,plan$control]),verify=b)
}

# Return the two mass columns, exact orientation decisions and
# balance statistics before averaging the 36 animal assignments.
nominate_centers <- function(d,score,initial,tri) {
  z <- copy(d)
  z[,c("score","k36_baseline","tri_baseline"):=list(score,initial,tri)]
  arms <- outer_quarters(z,"score")
  design <- timing_design(arms$d,"base")
  fit <- overlap_weights(arms$high,design)
  w <- matrix(0,nrow(d),2L)
  w[arms$rows,] <- cbind(fit$high,fit$low)
  support <- data.table(n_upper=sum(arms$high),n_lower=sum(!arms$high),
        ess_high=1/sum(fit$high^2),ess_low=1/sum(fit$low^2),lower=arms$lower,upper=arms$upper,
        max_smd=max(abs(fit$balance$weighted_smd)))
  selection <- list(landmark=arms$d$landmark,target=arms$high,upper=fit$high,lower=fit$low,terms=colnames(design))
  list(w=w,signed=w[,1]-w[,2],selection=selection,support=support)
}
nominate_sides <- function(d,score,initial,verify,region,index) {
  split <- list(split=index-1L,score=score,control=initial,verify=verify)
  fit <- nominate_flanks(d,"k36me2",region,"local",.25,split)
  if (!isTRUE(fit$audit$supported)) balance_failure(fit$audit$reason)
  use <- fit$pick$index
  w <- fit$weight
  info <- fit$audit[,.(n_right=right,n_left=used-right,ess_right,ess_left,cut,max_smd=max_abs_smd)]
  selection <- list(landmark=d$landmark[use],target=fit$pick$right,upper=2*w[use,2],lower=2*w[use,1],
        terms=fit$pick$columns)
  list(w=w,signed=w[,2]-w[,1],selection=selection,support=info)
}
scale_rotation <- function(i,d,versions,tri,stamp,total) {
  plan <- k36_roles()[[i]]
  label <- function(x) paste(x,collapse=",")
  design <- cbind(stamp,split=i-1L,selected=label(plan$selected),control=label(plan$control),
                  verified=label(plan$checked),total=total,eligible=nrow(d))
  signals <- Map(function(x,k)scale_evidence(x,plan,k),versions,names(versions))
  selection <- signals[[stamp$driver]]
  baseline <- signals[[stamp$baseline]]$control
  model <- tryCatch({
    if (stamp$region=="center") {
      nominate_centers(d,selection$score,baseline,rowMeans(tri[,1L,plan$control]))
    } else {
      nominate_sides(d,selection$score,baseline,selection$verify,stamp$region,i)
    }
  },BalanceFailure=function(e)e)
  if (inherits(model,"BalanceFailure"))
    return(list(failed=cbind(design,why=conditionMessage(model))))
  signed <- model$signed
  stopifnot(abs(sum(signed*baseline))<1e-7)
  result <- cbind(design,model$support,chosen_gap=sum(signed*selection$score),
        check_gap=sum(signed*selection$verify),
        positive_mass=sum(abs(signed)*(signed*selection$verify>0))/sum(abs(signed)))
  for (field in names(signals)) {
    names <- paste(c("selected","control","held"),field,sep="_")
    result[,(names):=lapply(signals[[field]],function(v)sum(v*signed))]
  }
  list(weight=model$w,support=result,pick=model$selection)
}

# No partial assignment panel is pooled. Restore zero weights
# for excluded sites only after fitting on eligible observations.
all_rotations <- function(d,version,tri,stamp,keep,workers) {
  fit <- parallel::mclapply(seq_len(36L),scale_rotation,d=d[keep],versions=version,tri=tri,
                          stamp=stamp,total=nrow(d),mc.cores=workers)
  bad <- which(!vapply(fit,is.list,TRUE))
  if (length(bad)) stop("Inspect split ",bad[1L]," ",fit[[bad[1L]]])
  support <- rbindlist(lapply(fit,"[[","support"))
  failed <- rbindlist(lapply(fit,"[[","failed"))
  picks <- lapply(fit,"[[","pick")
  result <- NULL
  if (!nrow(failed)) {
    result <- matrix(0,nrow(d),2L)
    result[keep,] <- Reduce("+",lapply(fit,"[[","weight"))/length(fit)
    required <- if (stamp$region=="center") 1 else .5
    stopifnot(max(abs(colSums(result)-required))<1e-10)
  }
  list(support=support,failed=failed,picks=picks,w=result,stamp=stamp)
}
save_k36_choices <- function(fits,weights,group) {
  prefix <- file.path(out,paste0("k36_metrics_",group,"_"))
  support <- rbindlist(lapply(fits,"[[","support"),fill=TRUE)
  failed <- rbindlist(lapply(fits,"[[","failed"),fill=TRUE)
  if (!ncol(failed)) failed <- data.table(region=character(),population=character(),driver=character(),
                                        baseline=character(),split=integer(),why=character())
  selected <- lapply(fits,function(x)x[c("stamp","picks")])
  write_precise(support,paste0(prefix,"support.tsv.gz"))
  write_precise(failed,paste0(prefix,"unsupported.tsv"))
  write_precise(rbindlist(weights),paste0(prefix,"weights.tsv.gz"))
  saveRDS(selected,paste0(prefix,"selections.rds"))
  print(support[,.(accepted=.N,eligible=first(eligible),checked=mean(check_gap)),by=scale_fields])
  cat("Saved",nrow(support),"accepted and",nrow(failed),"unsupported fits in",out,"\n")
}
