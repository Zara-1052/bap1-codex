# 86_chemical_balance/interval_groups.R
# Preserve the distinction between earlier studies of all tested
# loci and the later mask including chr8:30–72 Mb.
source("86_chemical_balance/pool_changes.R")
interval_groups <- function(d,unit) {
  sets <- list(all=rep(TRUE,nrow(d)),legacy_opposing=d$oppose,all_clean=d$clean_v2,
               opposing=d$oppose & d$clean_v2,depth=d$strong & d$clean_v2)
  if (unit=="genes") {
    sets$short <- d$width<10000L
    sets$long <- d$width>=50000L
    sets$long_clear <- d$width>=50000L & d$isolated
  } else {
    for (k in c("Up","Down","Invariant")) {
      sets[[k]] <- d$Annotation==paste0("K119ub_",k)
      sets[[paste0(k,"_depth")]] <- sets[[k]] & d$strong
    }
  }
  for (k in setdiff(names(sets),c("all","legacy_opposing")))
    sets[[k]] <- sets[[k]] & d$clean_v2
  sets
}
# Estimate a repeatable squared response by multiplying changes
# across separate measurements. This is not a sum of squared
# effects within one measurement. Negative products are possible.
cross_measurements <- function(d,left,right) {
  stopifnot(!length(intersect(left,right)))
  a <- observed_changes(d,left)
  b <- observed_changes(d,right)
  result <- list()
  for (key in c("M","H","S","T","amount","composition")) {
    result[[paste0("sq_",key)]] <- a[[key]]*b[[key]]
    result[[paste0("centered_",key)]] <- (a[[key]]-mean(a[[key]]))*(b[[key]]-mean(b[[key]]))
  }
  result$cross <- a$amount*b$composition+a$composition*b$amount
  result$MH <- .5*(a$M*b$H+b$M*a$H)
  result$joint_M_amount <- .5*(a$M*b$amount+b$M*a$amount)
  result$joint_M_composition <- .5*(a$M*b$composition+b$M*a$composition)
  residual <- result$sq_M-result$sq_amount-result$sq_composition-result$cross
  stopifnot(max(abs(residual))<1e-9)
  result
}
# Keep the means for each autosome omission. Mean-centering in the
# product columns is held fixed at the full group, as in the study.
group_means <- function(d) {
  delta <- observed_changes(d)
  batch <- cross_measurements(d,c(0L,2L),c(1L,3L))
  sex <- cross_measurements(d,c(0L,1L),c(2L,3L))
  metrics <- as.matrix(as.data.frame(c(delta,batch,
              list(sex_amount=sex$sq_amount,sex_composition=sex$sq_composition))))
  stopifnot(all(is.finite(metrics)))
  chr <- as.integer(sub("^chr","",d$chrom))
  sums <- rowsum(metrics,chr)
  mass <- tabulate(chr,nbins=19L)
  block <- matrix(0,19L,ncol(metrics),dimnames=list(autosomes,colnames(metrics)))
  block[as.integer(rownames(sums)), ] <- sums
  total <- colSums(block)
  deleted <- -sweep(block,2L,total)/(nrow(d)-mass)
  estimate <- rbind(all=total/nrow(d),deleted)
  estimate <- cbind(estimate,squared_gap=estimate[,"sq_composition"]-estimate[,"sq_amount"])
  stopifnot(max(abs(estimate[,"M"]-estimate[,"amount"]-estimate[,"composition"]))<1e-7)
  estimate
}
