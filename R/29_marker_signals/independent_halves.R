# 29_marker_signals/independent_halves.R
# The original genotype study split each condition by collection.
# The normal study has only one pair of preparations per half.
source("29_marker_signals/marker_measurements.R")
forecast_sources <- c("me1","normal")
forecast_modes <- c("map30","unique")
forecast_models <- c("raw","local","initial","joint","adult_A","adult_B")
forecast_prefix <- function(label,kind="me1") {
  folder <- if (label=="normal") file.path(marker_root,"extension") else marker_root
  file.path(folder,paste0(kind,"_",label,"_"))
}
measurement_halves <- function(signal,label) {
  y <- historical_log(signal+.25)
  n <- ncol(y)%/%2L
  stopifnot(n==if (label=="normal") 2L else 4L)
  groups <- if (label=="normal") list(A=1L,B=2L) else list(A=1:2,B=3:4)
  lapply(groups,function(i) {
    control <- ordered_mean(y[,i,drop=FALSE])
    mutant <- ordered_mean(y[,n+i,drop=FALSE])
    values <- data.table(ctrl=control,delta=mutant-control,mut=mutant)
    if (label=="normal") {
      setnames(values,c("P12","P94_minus_P12","P94"))
      setcolorder(values,c("P12","P94","P94_minus_P12"))
    }
    values
  })
}
adult_baseline <- function(d,rate) {
  x <- copy(d)
  z <- historical_log(rate+.25)
  x[,adult_A:=ordered_mean(z[,1:2])]
  x[,adult_B:=ordered_mean(z[,3:4])]
  x
}

# The forward comparison ranks sites using H3K27me1. The joint
# model adds H3K36me2 response and early chromatin changes. An
# adult baseline model uses control me3 values in one half only.
forecast_design <- function(d,method) {
  if (method=="raw") return(matrix(numeric(),nrow(d),0L))
  design <- candidate_covariates(d,"loc","k27me1_c")
  if (method=="local") return(design)
  extra <- c("initial_rna","k36me2_ctrl","k36me3_ctrl","pc_c","z_c","e_ub_c","e_ac_c","f_ac_c","f_ub_c")
  squares <- c("initial_rna","k36me2_ctrl","k36me3_ctrl","pc_c")
  responses <- c("k36me2_change","e_me3_d","e_ac_d","e_ub_d")
  if (method!="initial") {
    extra <- c(extra,responses)
    squares <- c(squares,responses)
  }
  for (field in extra) {
    v <- d[[field]]
    design <- cbind(design,v)
    colnames(design)[ncol(design)] <- field
    if (field %in% squares) {
      # The early changes were stored at single precision. The
      # individual K36 library means used double precision.
      term <- if (field %in% c("e_me3_d","e_ac_d","e_ub_d")) float32(v^2) else v^2
      design <- cbind(design,term)
      colnames(design)[ncol(design)] <- paste0(field,"_sq")
    }
  }
  if (method %in% c("adult_A","adult_B")) {
    v <- d[[method]]
    design <- cbind(design,adult_ctrl=v,adult_ctrl_sq=v^2)
  }
  design
}
forecast_fit <- function(d,score,validation,method) {
  limits <- as.numeric(quantile(score,c(.25,.75),type=7))
  if (limits[2L]<=limits[1L]) balance_failure("overlapping assignment thresholds")
  high <- score>=limits[2L]
  low <- score<=limits[1L]
  i <- which(high | low)
  design <- forecast_design(d[i],method)
  fit <- overlap_weights(high[i],design)
  w <- matrix(0,nrow(d),2L,dimnames=list(d$landmark,c("high","low")))
  w[i,] <- cbind(fit$high,fit$low)
  signed <- w[,1L]-w[,2L]
  support <- data.table(cut_low=limits[1L],cut_high=limits[2L],n_upper=sum(high),n_lower=sum(low),
      ess_upper=1/sum(fit$high^2),ess_lower=1/sum(fit$low^2),smd=max(c(0,abs(fit$balance$weighted_smd))),
      chosen=sum(signed*score),validation=sum(signed*validation),held_RNA=sum(signed*d$held_rna),
      early_K27=sum(signed*d$e_me3_d),adult_K27=sum(signed*d$me3_d),K36_change=sum(signed*d$k36me2_change),
      ac_change=sum(signed*d$ac_d),ub_change=sum(signed*d$ub_d),
      natural_nupper=sum(validation[high]>median(validation)),natural_nlower=sum(validation[low]<=median(validation)))
  pick <- list(landmark=d$landmark[i],high=high[i],upper=fit$high,lower=fit$low,columns=colnames(design))
  list(weights=w,support=support,pick=pick)
}
# A baseline match using adult A requires reading adult B. Retain
# the original upper and lower raw means alongside the log summaries.
readout_by_age <- function(d,groups,method,w) {
  draw <- resample_sides(d$chrom)
  effects <- libraries <- list()
  for (statistic in c("ratio","meanlog")) {
    measured <- genomic <- list()
    for (age in c("early","adult")) {
      i <- 1:8
      if (age=="adult" && method=="adult_A") i <- c(3,4,7,8)
      if (age=="adult" && method=="adult_B") i <- c(1,2,5,6)
      y <- groups[[age]]$rate[,i]
      outcome <- between_contrast(y,w,draw,statistic,pseudo=.25)
      measured[[age]] <- outcome$point
      genomic[[age]] <- group_change(outcome$sampled)
      info <- groups[[age]]$meta[i]
      libraries[[paste(statistic,age)]] <- cbind(statistic=statistic,stage=age,
         info[,.(key,group=condition,age,rep)],upper=colSums(y*w[,1L]),lower=colSums(y*w[,2L]),
         contrast=outcome$point)
    }
    result <- age_effect(measured$early,measured$adult)
    genomic$interaction <- genomic$adult-genomic$early
    for (key in names(genomic)) {
      limits <- as.numeric(quantile(genomic[[key]],c(.025,.975),type=7))
      result[,(paste0(key,c("_chr_low","_chr_high"))):=as.list(limits)]
    }
    signed <- w[,1L]-w[,2L]
    effects[[statistic]] <- cbind(statistic=statistic,result,
        RNA_held=sum(signed*d$held_rna),K36_change=sum(signed*d$k36me2_change),
        H3K27ac=sum(signed*d$ac_d),H2Aub=sum(signed*d$ub_d),
        weighted_new_upper=sum(w[,1L]*d$relative_new),weighted_new_lower=sum(w[,2L]*d$relative_new))
  }
  list(effects=rbindlist(effects),samples=rbindlist(libraries))
}
outcome_panels <- function(mode) {
  stages <- c("early","adult")
  setNames(lapply(stages,function(age) {
    x <- marker_inputs(age)
    list(rate=x$measurements[[mode]]$rate,meta=x$meta)
  }),stages)
}
