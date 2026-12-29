# 68_pairs/balanced_backgrounds.R
# Match the two H backgrounds without using any nanopore measurement.
source("68_pairs/call_background.R")
# For each word and total-modification interval, assign the lesser
# count as common mass. Sum the stratum totals after reweighting.
background_sets <- function(d) {
  a <- d$cells
  low <- a[,,"lowH","n"]
  high <- a[,,"highH","n"]
  shared <- pmin(low,high)
  pool <- function(label,weight) {
    result <- a[,1,label,]*weight[,1]
    for (band in 2:6) result <- result+a[,band,label,]*weight[,band]
    result
  }
  full <- matrix(1,nrow(low),ncol(low))
  matched_low <- pool("lowH",ratio_or_zero(shared,low))
  matched_high <- pool("highH",ratio_or_zero(shared,high))
  stopifnot(max(abs(matched_low[,"n"]-rowSums(shared)))<1e-8,
            max(abs(matched_high[,"n"]-rowSums(shared)))<1e-8)
  list(lowT=d$lowT,all=d$all_sites,unmatched_lowH=pool("lowH",full),
       unmatched_highH=pool("highH",full),matched_lowH=matched_low,matched_highH=matched_high)
}

# Weighted least squares on the oriented word aggregates. One row in
# v represents the sum across all retained sites with this word.
background_effects <- function(v,profile) {
  x <- sequence_matrix(profile,0:4095,"strand")[,c("A","B","TM","D1")]
  palindrome <- 0:4095==profile$complement
  n <- v[,"n"]
  gram <- crossprod(x*n,x)
  stopifnot(kappa(gram,exact=TRUE)<100)
  ref <- data.frame(sample="reference",n=sum(n),motifs=sum(n>0),
            lab_T=sum(v[,"lab_T"])/sum(n),lab_H=sum(v[,"lab_H"])/sum(n))
  records <- list(ref)
  for (mouse in mouse_ids) {
    one_side <- function(side) {
      z <- v[,paste(mouse,side,observation_names,sep="_")]
      colnames(z) <- observation_names
      z
    }
    plus <- one_side("plus")
    minus <- one_side("minus")
    delta <- plus-minus
    pooled <- colSums((plus+minus)/2)/sum(n)
    slope <- solve(gram,crossprod(x,delta))
    row <- c(setNames(pooled,paste0("mean_",observation_names)),mass_share=100*unname(pooled["H"]/pooled["T"]))
    for (feature in c("A","TM")) {
      strong <- abs(x[,feature])>=1
      weight <- sum(n[strong])
      gap <- colSums(sign(x[strong,feature])*delta[strong,])/weight
      row[paste0(feature,"_strong_n")] <- weight
      row[paste(feature,"slope",observation_names,sep="_")] <- slope[feature,]
      row[paste(feature,"gap",observation_names,sep="_")] <- gap
    }
    row["palindrome_n"] <- sum(n[palindrome])
    row[paste0("palindrome_",observation_names)] <- colSums(delta[palindrome,])/sum(n[palindrome])
    records[[mouse]] <- data.frame(sample=mouse,as.list(row))
  }
  dplyr::bind_rows(records)
}
