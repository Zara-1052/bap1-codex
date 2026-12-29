# 78_cortical_tet/comparing_assays.R
# Measurements are converted to percentages before any subtraction.
# BS reports S and bACE reports H. Both enter the derived M estimate.
source("78_cortical_tet/array_inputs.R")
source("72_tet_changes/gene_groups.R")
array_contrasts <- c(Hxd="WT",KO="WT",AK="AC",EK="EC")
array_marks <- c("h","m","s")
assay_percentages <- function(d) {
  result <- list()
  for (genotype in c("WT","KO","Hxd")) {
    names <- paste0(genotype,1:8)
    b <- as.matrix(d[paste0(names,"_BS")])
    h <- as.matrix(d[paste0(names,"_bACE")])
    result[[paste0(genotype,"_h")]] <- 100*h
    result[[paste0(genotype,"_m")]] <- 100*(b-h)
    result[[paste0(genotype,"_s")]] <- 100*b
  }
  groups <- c("EC","EK","AC","AK")
  for (i in seq_along(groups)) {
    first <- 4L*(i-1L)
    prefix <- paste0("lib",first+0:3)
    h <- as.matrix(d[paste0(prefix,"_h")])
    m <- as.matrix(d[paste0(prefix,"_m")])
    result[[paste0(groups[i],"_h")]] <- 100*h
    result[[paste0(groups[i],"_m")]] <- 100*m
    result[[paste0(groups[i],"_s")]] <- 100*(m+h)
  }
  stopifnot(!any(vapply(result,anyNA,TRUE)))
  result
}
# Match both bases of the array CG target. Some targets extend
# across an interval edge although the C itself is outside it.
probe_overlap <- function(d,regions) {
  stopifnot(all(d$end>d$start))
  flag <- logical(nrow(d))
  for (chr in chromosomes) {
    i <- which(d$chrom==chr)
    spans <- regions[regions$chrom==chr, ]
    flag[i] <- findInterval(d$end[i]-1L,sort(spans$start))>findInterval(d$start[i],sort(spans$end))
  }
  flag
}
# Use the mean over selected probes for each sample. Preserve
# input order within a probe set for the historical accumulation.
sample_averages <- function(x,indices) {
  if (is.logical(indices)) indices <- which(indices)
  stopifnot(length(indices)>0L,!anyNA(indices))
  unname(rowsum(x[indices, ,drop=FALSE],rep(1L,length(indices)))[1, ])/length(indices)
}

# Cortex mice are independent groups of possibly unequal sizes.
# Adult lab pools are paired by sex and batch. The full P12 set
# fits an additive sex effect, with no arbitrary pair assignment.
assay_interval <- function(mut,ctrl,method) {
  effect <- mean(mut)-mean(ctrl)
  if (method=="sex_adjusted") {
    y <- c(ctrl,mut)
    X <- cbind(intercept=1,genotype=rep(0:1,each=4L),male=rep(c(0,0,1,1),2))
    model <- lm.fit(X,y)
    stopifnot(abs(model$coefficients[2]-effect)<1e-10)
    df <- model$df.residual
    se <- sqrt(sum(model$residuals^2)/df*solve(crossprod(X))[2,2])
  } else if (method=="paired") {
    stopifnot(length(mut)==length(ctrl))
    df <- length(mut)-1L
    se <- sd(mut-ctrl)/sqrt(length(mut))
  } else {
    stopifnot(method=="Welch")
    v <- c(var(mut)/length(mut),var(ctrl)/length(ctrl))
    df <- sum(v)^2/sum(v^2/c(length(mut)-1L,length(ctrl)-1L))
    se <- sqrt(sum(v))
  }
  half <- qt(.975,df)*se
  list(effect=effect,lo=effect-half,hi=effect+half,df=df,se=se,method=method)
}
# The input vectors hold sample means or sample-specific differences
# of tails. Numbered columns retain the within-fold ordering.
estimate_assays <- function(values,full_p12=FALSE,chip_split=FALSE) {
  tests <- if (chip_split) c("KO","Hxd","AK") else names(array_contrasts)
  results <- list()
  for (mutant in tests) for (mark in array_marks) {
    control <- array_contrasts[[mutant]]
    a <- values[[paste(control,mark,sep="_")]]
    b <- values[[paste(mutant,mark,sep="_")]]
    method <- if (mutant=="EK" && full_p12) "sex_adjusted" else
              if (mutant %in% c("AK","EK")) "paired" else "Welch"
    effect <- assay_interval(b,a,method)
    named <- function(x,label) as.list(setNames(x,paste0(label,seq_along(x)-1L)))
    results[[paste(mutant,mark)]] <- data.frame(assay=mutant,mark,ctrl=mean(a),mut=mean(b),
             effect,n_ctrl=length(a),n_mut=length(b),named(a,"ctrl"),named(b,"mut"))
  }
  dplyr::bind_rows(results)
}
