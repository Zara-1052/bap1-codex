# 29_contacts/section_29n05_contact_covariance.R
# Does H3K27me3 change covary more strongly with the contact-favored partner?
# Unit    an active summit representing a 25 kb bin, grouped by distance and boundary status
# Inputs  29n01 chromosome assignments and 29n04 within-site contrasts
# Outputs 29_contacts/tables/ contact_covariance_*.tsv, components and resampling draws
# Working directory research/R
# Rscript 29_contacts/section_29n05_contact_covariance.R

library(data.table)
setDTthreads(1L)
source("29_contacts/neighbor_precision.R")
source("shared/precision.R")
out <- "29_contacts/tables"
pairs <- readRDS(file.path(out,"neighbor_contrasts.rds"))
focal <- readRDS(file.path(out,"neighbor_focal.rds"))
variables <- c("method","band","category","signal")
minimum_sites <- 50L
scopes <- c("training","holdout","all")

# 29n05.1  Remove a chromosome-wide mean from each of the three signals ----
# Each central bin receives equal weight. Its favored and other
# values already average the eligible lags. The second moment
# includes the variability among those lags, before averaging.
pairs[,group_id:=.GRP,by=c(variables,"chrom")]
n <- tabulate(pairs$group_id)
total <- group_sum_single(pairs$focal,pairs$group_id)
focal_mean <- float32(total/n)
pairs[,response:=float32(focal-focal_mean[group_id])]
pairs[,c("mean_h","mean_l"):=list(mean(favored),mean(other)),by=group_id]
pairs[,more:=response*(favored-mean_h)]
pairs[,less:=response*(other-mean_l)]
pairs[,denominator:=.5*(favored_sq-mean_h^2+other_sq-mean_l^2)]
squared <- group_sum_single(float32(pairs$response^2),pairs$group_id)
components <- pairs[,.(n=.N,n_pairs=sum(n),y=squared[group_id[1]],x=sum(denominator),
                       more=sum(more),less=sum(less),close=sum(favored_closer),far=sum(other_closer)),
                    by=c(variables,"chrom")]
components[,held:=chrom %in% unique(focal[held==TRUE,chrom])]
setorderv(components,c(variables,"chrom"))
write_precise(components,file.path(out,"neighbor_covariance_terms.tsv.gz"))
print(components[method=="P13_ice_ctrl" & band=="2_4" & category=="all" & signal=="A0_diff"][1:3])

# 29n05.2  Resample whole chromosomes, including the five-chromosome subset ----
# The recorded program restarted its generator at each comparison.
# Even with five chromosomes this uses 2,000 multinomial draws, in
# contrast to the full enumeration in the joint peak-rate analysis.
resample <- function(k) {
  rng <- np$random$default_rng(19753L)
  sample <- reticulate::py_to_r(rng$multinomial(as.integer(k),as.list(rep(1/k,k)),size=2000L))
  stopifnot(all(rowSums(sample)==k))
  sample
}
copies <- lapply(1:19,resample)
saveRDS(copies,file.path(out,"neighbor_draws.rds"))
contrast <- function(s) {
  k <- nrow(s)
  observed <- sum(s$n)
  contributing <- sum(s$n_pairs)
  norm <- sqrt(sum(s$x)*sum_single(s$y))
  if (norm<1e-10) return(data.table(n=observed,n_pairs=contributing,nchr=k))
  favored <- sum(s$more)/norm
  other <- sum(s$less)/norm
  difference <- (sum(s$more)-sum(s$less))/norm
  # The bootstrap multiplies mixed-precision columns after promotion
  # to double. A draw needs nonzero spread in both sets of signals.
  boot <- copies[[k]]%*%as.matrix(s[,.(x,y,more,less)])
  keep <- boot[,"x"]>1e-12 & boot[,"y"]>1e-12
  score <- (boot[keep,"more"]-boot[keep,"less"])/sqrt(boot[keep,"x"]*boot[keep,"y"])
  ci <- quantile(score,c(.025,.975),names=FALSE)
  data.table(n=observed,n_pairs=contributing,nchr=k,favored,other,diff=difference,
      low=ci[1],high=ci[2],closer=sum(s$close)/observed,farther=sum(s$far)/observed)
}

# 29n05.3  Preserve strata with insufficient coverage as exclusions ----
# Compare change against change using independent adult halves.
# P_wt instead compares adult change to prior P12 abundance.
counts <- list()
for (label in scopes) {
  take <- switch(label,training=!components$held,holdout=components$held,all=rep(TRUE,nrow(components)))
  d <- components[take]
  d[,tested:=sum(n)>=minimum_sites,by=variables]
  counts[[label]] <- d[,.(n=sum(n),nchr=.N,tested=tested[1]),by=variables]
  estimates <- d[tested==TRUE,contrast(.SD),by=variables]
  print(estimates[method=="P13_ice_ctrl" & category=="all",.(band,signal,n,n_pairs,diff,low,high,closer)])
  write_precise(estimates,file.path(out,paste0("contact_covariance_",label,".tsv")))
}
fwrite(rbindlist(counts,idcol="scope"),file.path(out,"neighbor_covariance_support.tsv"),sep="\t")
cat("Saved covariance, uncertainty and excluded strata in",out,"\n")
