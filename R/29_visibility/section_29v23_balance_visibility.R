# 29_visibility/section_29v23_balance_visibility.R
# After balancing the observable sequence, do peak acquisition and RING1B still differ?
# Unit    a binary event rate per comparison arm or an individual RING1B signal in one library
# Inputs  29v22 measured events and technical covariates, 29r09 prior matched-model checks
# Outputs 29_visibility/tables/ visibility_events, omissions, ring_signal, support failures and weights
# From research/R in mariner_env run
# Rscript 29_visibility/section_29v23_balance_visibility.R

library(data.table)
setDTthreads(1L)
source("29_visibility/visibility_groups.R")
out <- visibility_root
d <- readRDS(file.path(out,"event_predictors.rds"))
groups <- visible_groups(d)
omissions <- c("none",paste0("chr",1:19))
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))

# 29v23.1  Follow the joint comparison with and without reference matching ----
# Compare the joint classifier with all other sites first.
# Matching can move the observed rates by placing greater mass
# on positions that have comparable visibility across the groups.
x <- groups$joint
before <- visibility_arms(x,"raw",FALSE)
after <- visibility_arms(x,"raw",TRUE)
for (a in list(before,after)) {
  first <- sum(a$first*x$relative_new)
  second <- sum(a$second*x$relative_new)
  print(data.table(terms=length(a$terms),first,second,ratio=first/second,
          mask_high=sum(a$first*x$fraction),mask_low=sum(a$second*x$fraction)))
}

# 29v23.2  Estimate frequencies after adjusting for genomic context ----
# The RING1B models use the earlier control and then the measured
# K36 and P12 responses. Extreme weights can make the adjusted
# result imprecise even when event counts are unchanged.
one_comparison <- function(task) {
  g <- groups[[task$exposure]]
  omit <- task$omitted
  x <- g[chrom!=omit]
  fit <- tryCatch(visibility_arms(x,task$model,task$visibility),BalanceFailure=function(e)e)
  if (inherits(fit,"BalanceFailure")) return(list(error=cbind(task,reason=conditionMessage(fit))))
  a <- fit$first
  b <- fit$second
  outcome <- visible_events[[task$exposure]]
  y <- 1*as.matrix(x[,..outcome])
  first <- colSums(y*a)
  second <- colSums(y*b)
  use <- x$case
  info <- data.table(n_case=sum(use),n_rest=sum(!use),ess_case=1/sum(a^2),ess_rest=1/sum(b^2),
     n_terms=length(fit$terms),max_smd=fit$worst,fraction_first=sum(a*x$fraction),fraction_second=sum(b*x$fraction),
     usable180_first=sum(a*x$usable180),usable180_second=sum(b*x$usable180))
  events <- cbind(task,info,data.table(endpoint=outcome,events_case=colSums(y[use,,drop=FALSE]),
      events_rest=colSums(y[!use,,drop=FALSE]),rate_case=first,rate_rest=second,
      difference=first-second,relative=ifelse(first*second>0,first/second,NA_real_)))
  signal <- weights <- NULL
  if (omit=="none") weights <- cbind(task,data.table(landmark=x$landmark,first=a,second=b))
  if (task$exposure=="acquired") {
     panel <- as.matrix(x[,..visible_ring])
     contrast <- log2(colSums(panel*a)/colSums(panel*b))
     stopifnot(all(is.finite(contrast)))
     delta <- contrast[4:6]-contrast[1:3]
     half <- qt(.975,2)*sd(delta)/sqrt(3)
     signal <- cbind(task,data.table(effect=mean(delta),low=mean(delta)-half,high=mean(delta)+half,
             ctrl=mean(contrast[1:3]),mut=mean(contrast[4:6]),min=min(delta),max=max(delta)))
  }
  list(events=events,signal=signal,weights=weights)
}
plans <- CJ(exposure=names(groups),model=names(visible_designs),omitted=omissions,
            visibility=c(FALSE,TRUE),sorted=FALSE)
plans <- plans[!startsWith(model,"ring") | exposure=="acquired"]
fits <- parallel::mclapply(seq_len(nrow(plans)),function(i)one_comparison(plans[i]),mc.cores=workers)
bad <- which(!vapply(fits,is.list,TRUE))
if (length(bad)) stop("Review fit ",bad[1L]," ",fits[[bad[1L]]])
failures <- rbindlist(lapply(fits,"[[","error"))
if (!ncol(failures)) failures <- cbind(plans[0],reason=character())
refits <- rbindlist(lapply(fits,"[[","events"))
weights <- rbindlist(lapply(fits,"[[","weights"))
signal <- rbindlist(lapply(fits,"[[","signal"))
write_precise(failures,file.path(out,"visibility_unsupported.tsv"))
write_precise(refits,file.path(out,"visibility_omissions.tsv.gz"))
write_precise(weights,file.path(out,"visibility_weights.tsv.gz"))
write_precise(signal,file.path(out,"visibility_ring_signal.tsv"))

# 29v23.3  Use the same chromosome omissions on both sides of a change ----
# Report ratios of ratios and differences of differences. Refit
# both models after every omission. Without a complete paired
# series of fits the interval and point estimate stay out.
limits <- function(z) {
  missing <- nrow(z)!=2L*length(omissions)
  if (missing) return(NULL)
  versions <- lapply(c(FALSE,TRUE),function(flag) z[visibility==flag][match(omissions,omitted)])
  rows <- list()
  for (i in 1:2) {
    d <- versions[[i]]
    stopifnot(identical(d$omitted,omissions))
    current <- d[1L,!"omitted"]
    for (metric in c("relative","difference")) {
      ratio <- metric=="relative"
      value <- d[[metric]]
      bounds <- visibility_limits(value,ratio)
      current[,(paste0(metric,c("_low","_high"))):=as.list(bounds)]
      if (i==2L) {
        baseline <- versions[[1L]][[metric]]
        delta <- if (ratio) value/baseline else value-baseline
        interval <- visibility_limits(delta,ratio)
        current[,(paste0(metric,c("_change","_change_low","_change_high"))):=as.list(c(delta[1L],interval))]
      }
    }
    rows[[i]] <- current
  }
  rbindlist(rows,fill=TRUE)
}
summary <- refits[,limits(.SD),by=.(exposure,model,endpoint)]
print(summary[endpoint %in% c("relative_new","ring_gain") & visibility==TRUE,
  .(exposure,model,endpoint,relative,relative_low,relative_high,relative_change)])
print(signal[omitted=="none",.(model,visibility,effect,low,high)])
write_precise(summary,file.path(out,"visibility_events.tsv"))
cat("Saved",nrow(summary),"matched rates and",nrow(failures),"failed models in",out,"\n")
