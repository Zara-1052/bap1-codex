# 87_activity_history/history_ratios.R
source("87_activity_history/history_groups.R")
source("87_activity_history/age_effects.R")

# Average before or after the log. In the second case every site
# retains its own pseudocount. Only the CPM estimator uses depth.
pair_estimate <- function(signal,w,method="RoM",depth=NULL) {
  if (method=="RoM") {
    means <- crossprod(w,signal)
    return(log2(means[1,]/means[2,]))
  }
  if (method=="RoM_trim10") {
    trimmed <- function(ix) apply(signal[ix,,drop=FALSE],2,mean,trim=.1)
    return(log2(trimmed(w[,1]>0)/trimmed(w[,2]>0)))
  }
  if (method=="MoL_cpm0.1") {
    stopifnot(length(depth)==ncol(signal))
    logged <- log2(sweep(1e6*signal,2,depth,"/")+.1)
  } else {
    offset <- as.numeric(sub("^MoL_p","",method))
    logged <- log2(signal+offset)
  }
  means <- crossprod(w,logged)
  means[1,]-means[2,]
}

# Every analysis shares the 87t04 row order and the same 18 libraries.
# For the direct contrast subtract the two separately weighted ratios
# inside each library to preserve their correlation.
audit_pairs <- function(groups,sites) {
  pair <- function(name,model) {
    w <- history_pair(groups,name,model)[sites$full_row,]
    stopifnot(all(abs(colSums(w)-1)<1e-11))
    w
  }
  series <- list(frank_late_early=list(pair("FrankPeaks","raw")))
  for (model in c("all_measured","raw")) {
    frank <- pair("Frank",model)
    zhao <- pair("Zhao",model)
    prefix <- paste0("history_",model,"_")
    series[[paste0(prefix,"Frank_minus_Zhao")]] <- list(frank,zhao)
    series[[paste0(prefix,"Frank")]] <- list(frank)
    series[[paste0(prefix,"Zhao")]] <- list(zhao)
  }
  series
}
report_ratio <- function(signal,pairs,method,depth=NULL) {
  high_low <- pair_estimate(signal,pairs[[1]],method,depth)
  if (length(pairs)==2L)
    high_low <- high_low-pair_estimate(signal,pairs[[2]],method,depth)
  unname(high_low)
}
