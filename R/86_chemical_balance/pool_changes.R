# 86_chemical_balance/pool_changes.R
# All percentages in this chapter use summed classified counts over
# one eligible interval in one pool. Use identical matched pool order
# for 5mCG, 5hmCG and total, including untyped modification.
source("80_discordance/intervals.R")
source("shared/precision.R")
chemistry_root <- "86_chemical_balance"
chemistry_tables <- file.path(chemistry_root,"tables")
pool_labels <- c("F1","F2","M1","M2")
components <- c("M","H","S","T","F","amount","composition")
read_chemistry <- function(unit) readRDS(file.path(chemistry_tables,paste0(unit,"_chemistry.rds")))
# For one mark take the counts from the 07c position-corrected
# measurement. Keep depth and all per-pool amounts visible together.
chemical_percentages <- function(d,samples) {
  count <- function(key) {
    columns <- paste(samples$sample_id,key,sep="_")
    x <- as.matrix(d[columns])
    storage.mode(x) <- "double"
    colnames(x) <- samples$sample_id
    x
  }
  depth <- count("total_c")
  M <- count("mc")
  H <- count("hmc")
  T <- count("modc")
  stopifnot(min(depth)>0,all(M+H<=T),all(T<=depth))
  list(depth=depth,M=100*M/depth,H=100*H/depth,T=100*T/depth,modified=M+H)
}
# Each matrix has the four controls first and four mutants second.
# Decompose 5mCG as the product of typed modified CG and 1 - H share.
split_methylation <- function(p) {
  S <- p$M+p$H
  fraction <- p$H/ifelse(S>0,S,NA_real_)
  change <- function(x) x[,5:8,drop=FALSE]-x[,1:4,drop=FALSE]
  delta <- lapply(list(M=p$M,H=p$H,T=p$T,S=S,F=100*fraction),change)
  mean_h_share <- .5*(fraction[,5:8]+fraction[,1:4])
  mean_total <- .5*(S[,5:8]+S[,1:4])
  delta$amount <- (1-mean_h_share)*delta$S
  delta$composition <- -mean_total*delta$F/100
  defined <- rowSums(S>0)==8L
  error <- delta$amount+delta$composition-delta$M
  stopifnot(max(abs(error[defined, ]))<1e-10)
  list(delta=delta,defined=defined,S=S,share=100*fraction)
}
# Attach the three calls through the corrected row ID. A call uses
# the fitted direction at q<.05, independent of the descriptive sign.
attach_calls <- function(d,effects,measurements) {
  labels <- c(M="mc",H="hmc",T="modc")
  for (k in names(labels)) {
    x <- effects[effects$mark==labels[k], ]
    j <- match(d$row_id,x$row_id)
    stopifnot(!anyNA(j),!anyDuplicated(x$row_id),length(j)==nrow(x))
    bad <- which(d$start!=x$zero_based_start[j] | d$end!=x$exclusive_end[j] | d$chrom!=x$chrom[j])
    if (length(bad)) stop("Effect interval differs at row ",d$row_id[bad[1]])
    stopifnot(max(abs(rowMeans(measurements$delta[[k]])-x$effect[j]))<1e-6)
    d[[paste0("call_",k)]] <- x$call[j]
  }
  d
}
pool_mean <- function(d,field,which=0:3) {
  values <- d[paste0(field,which)]
  Reduce("+",values)/length(which)
}
observed_changes <- function(d,pools=0:3) setNames(lapply(components,function(k) pool_mean(d,k,pools)),components)
