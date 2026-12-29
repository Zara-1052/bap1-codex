# 29_marker_signals/match_k36.R
# Reverse the initial H3K27me1 selection question. Choose the
# extremes by K36 and balance additional measurements before
# comparing independent H3K27me3 and held RNA outcomes.
source("29_marker_signals/independent_halves.R")

# Rotate disjoint sex-balanced pairs through selection, control
# and validation. The original 29h02 design is expanded only by
# the named measurement columns.
adjusted_quarters <- function(d,k36,tag,extras,index) {
  plan <- k36_roles()[[index]]
  x <- copy(d)
  a <- k36$k36me2
  b <- k36$k36me3
  response <- a[,2L,]-a[,1L,]
  x[,score:=ordered_mean(response[,plan$selected])]
  x[,k36_baseline:=ordered_mean(a[,1L,plan$control])]
  x[,tri_baseline:=ordered_mean(b[,1L,plan$control])]
  arms <- outer_quarters(x,"score")
  design <- timing_design(arms$d,"base")
  if (ncol(extras)) {
    extra <- extras[arms$rows,,drop=FALSE]
    colnames(extra) <- paste0("adjust_",colnames(extra))
    design <- cbind(design,extra)
  }
  fit <- tryCatch(overlap_weights(arms$high,design),BalanceFailure=function(e)e)
  key <- data.table(tag=tag,split=index-1L)
  if (inherits(fit,"BalanceFailure")) return(list(failed=cbind(key,error=conditionMessage(fit))))
  w <- matrix(0,nrow(d),2L,dimnames=list(d$landmark,c("high","low")))
  w[arms$rows,] <- cbind(fit$high,fit$low)
  signed <- w[,1L]-w[,2L]
  support <- cbind(key,data.table(ess_high=1/sum(fit$high^2),ess_low=1/sum(fit$low^2),
      upper_n=sum(arms$high),lower_n=sum(!arms$high),max_smd=max(abs(fit$balance$weighted_smd)),
      selected=sum(signed*x$score),reserved=sum(signed*ordered_mean(response[,plan$checked])),
      RNA_held=sum(signed*x$held_rna)))
  pick <- list(landmark=arms$d$landmark,high=arms$high,upper=fit$high,lower=fit$low,columns=colnames(design))
  list(weights=w,support=support,pick=pick)
}
balance_center <- function(d,k36,tag,extras=matrix(numeric(),nrow(d),0L),workers=1L) {
  stopifnot(nrow(extras)==nrow(d))
  results <- parallel::mclapply(seq_along(k36_roles()),function(i)adjusted_quarters(d,k36,tag,extras,i),
                                mc.cores=workers)
  bad <- which(!vapply(results,is.list,TRUE))
  if (length(bad)) stop(tag," ",bad[1L]," ",results[[bad[1L]]])
  support <- rbindlist(lapply(results,"[[","support"))
  failures <- rbindlist(lapply(results,"[[","failed"))
  if (!nrow(failures)) failures <- data.table(tag=character(),split=integer(),error=character())
  picks <- lapply(results,"[[","pick")
  w <- Filter(Negate(is.null),lapply(results,"[[","weights"))
  if (!length(w)) return(list(weights=NULL,support=support,failures=failures,picks=picks))
  average <- Reduce("+",w)/length(w)
  stopifnot(all(abs(colSums(average)-1)<1e-8))
  list(weights=average,support=support,failures=failures,picks=picks)
}

