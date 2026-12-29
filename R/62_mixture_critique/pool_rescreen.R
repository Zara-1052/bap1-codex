# 62_mixture_critique/pool_rescreen.R
# Each eligible window has measured DNA regardless of its eventual
# screening label. Use the full 55g grid so new labels remain possible.
source("62_mixture_critique/dna_inputs.R")
source("55_regulatory/repeat_nominations.R")
pool_names <- c("F1","F2","M1","M2")
adult_batch <- setNames(as.integer(substr(pool_names,2,2)),pool_names)
dna_fields <- c(T="total",H="hmc",M="mc")

# Return all eligible 500 bp windows in genomic order,
# the thresholds used in the pooled analysis and all 16 DNA columns.
pool_windows <- function(collections) {
  markers <- c("chrom","start","n",paste0(marks,"_d"),paste0(marks,"_pool"))
  fields <- c(markers,unlist(lapply(dna_fields,paste0,0:15),use.names=FALSE))
  rows <- lapply(autosomes,function(chr) collection_panel(chr,collections)[fields])
  d <- dplyr::bind_rows(rows)
  index <- match(d$chrom,autosomes)*1e9+d$start
  stopifnot(all(diff(index)>0),all(d$n>=5L),all(d$start%%500L==0L))
  d
}
# The early and adult library indices follow suffix and batch
# respectively. A single remaining adult pool contributes weight one.
screen_levels <- function(x,mark,ids) {
  stopifnot(length(ids) %in% 1:2)
  first <- x[[paste0(mark,ids[1]-1L)]]
  if (length(ids)==1L) return(first)
  second <- x[[paste0(mark,ids[2]-1L)]]
  (first+second)/2
}
# Return the screening shift across all windows. Compute four levels
# only in nominated windows for the subsequent overlap weights.
pool_screen <- function(x,early,adult) {
  p12 <- screen_levels(x,"total",early)
  late <- screen_levels(x,"total",adult)
  change <- late-p12
  gain <- which(change>=20)
  selected <- gain[x$KR[gain] | x$Ac[gain]]
  h12 <- screen_levels(x,"hmc",early)[selected]
  h39 <- screen_levels(x,"hmc",adult)[selected]
  control <- data.frame(T12=p12[selected],Tadult=late[selected],H12=h12,Hadult=h39)
  stopifnot(all(is.finite(change)),all(is.finite(as.matrix(control))),
            !any(x$KR[selected] & x$Ac[selected]))
  list(gain=gain,change=change,index=selected,levels=control)
}

# Sort bins by increasing P12 T, adult T, P12 H and adult H.
# A window belongs to just one class. If only one class occurs in its
# stratum it receives zero weight. Return all members, including zeros.
balance_pools <- function(screen,kr,fixed_bins=NULL) {
  i <- screen$index
  if (is.null(fixed_bins)) {
    bins <- with(screen$levels,cbind(T12=floor(T12/10),Tadult=floor(Tadult/10),
                                   H12=floor(H12/5),Hadult=floor(Hadult/5)))
  } else {
    stopifnot(nrow(fixed_bins)==length(i),ncol(fixed_bins)==4L)
    bins <- fixed_bins
  }
  code <- ((bins[,1]*12+bins[,2])*22+bins[,3])*22+bins[,4]
  stopifnot(min(bins)>=0,max(bins[,1:2])<=10,max(bins[,3:4])<=20)
  strata <- match(code,sort(unique(code)))
  is_kr <- kr[i]
  frequency <- cbind(Ac=tabulate(strata[!is_kr],max(strata)),
                     KR=tabulate(strata[is_kr],max(strata)))
  mass <- pmin(frequency[,"Ac"],frequency[,"KR"])
  weight <- mass[strata]/frequency[cbind(strata,1L+is_kr)]
  stopifnot(sum(mass)>100,all(weight>=0 & weight<=1))
  for (arm in c(TRUE,FALSE)) {
    w <- weight[is_kr==arm]
    if (abs(sum(w)-sum(mass))>1e-7) stop("Unequal retained mass in arm ",arm)
  }
  list(gain=screen$gain,index=i,KR=is_kr,bins=bins,strata=strata,
       frequency=frequency,mass=mass,weight=weight)
}

# For one arm return support and the weighted mean of the raw
# mutant-control differences. The paired control level diagnoses
# residual imbalance after fixing the screening distribution.
arm_change <- function(x,balance,arm,test) {
  selected <- balance$KR==(arm=="KR")
  use <- selected & balance$weight>0
  rows <- balance$index[use]
  w <- balance$weight[use]/sum(balance$weight[use])
  result <- c(eligible=sum(selected),kept=length(rows),effective=1/sum(w^2))
  for (mark in names(dna_fields)) {
    control <- x[[paste0(dna_fields[mark],test-1L)]][rows]
    mutant <- x[[paste0(dna_fields[mark],test+4L-1L)]][rows]
    result[mark] <- sum(w*(mutant-control))
    result[paste0("C_",mark)] <- sum(w*control)
  }
  setNames(result,paste0(arm,"_",names(result)))
}
response_difference <- function(x,balance,test) {
  kr <- arm_change(x,balance,"KR",test)
  ac <- arm_change(x,balance,"Ac",test)
  fields <- c("T","H","M","C_T","C_H","C_M")
  change <- kr[paste0("KR_",fields)]-ac[paste0("Ac_",fields)]
  z <- c(normal_gain=length(balance$gain),kr,ac,setNames(change,paste0("diff_",fields)))
  stopifnot(all(is.finite(z)))
  as.data.frame(t(z))
}
