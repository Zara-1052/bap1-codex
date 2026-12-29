# 29_timing/age_effects.R
# Estimate mutant minus control at each age, then adult minus P12.
# The two ages use different animals and independent variances.
source("29_timing/age_panels.R")
use_samples <- function(age,rule) {
  if (age=="P12" && rule=="balance_A") return(c(3L,4L,7L,8L))
  if (age=="P12" && rule=="balance_B") return(c(1L,2L,5L,6L))
  1:8
}
# Combine independent group means, with the signs of their contrast
# supplied by the caller. Each variance is the group-mean variance.
welch_limits <- function(groups) {
  effect <- sum(vapply(groups,mean,0))
  variance <- vapply(groups,function(x)var(x)/length(x),0)
  df <- sum(variance)^2/sum(variance^2/(lengths(groups)-1L))
  bound <- qt(.975,df)*sqrt(sum(variance))
  c(effect=effect,low=effect-bound,high=effect+bound,df=df)
}
age_effect <- function(early,adult) {
  nr <- length(early)%/%2L
  na <- length(adult)%/%2L
  stopifnot(2L*nr==length(early),2L*na==length(adult),nr>=2L,na>=2L)
  c0 <- early[seq_len(nr)]
  m <- early[nr+seq_len(nr)]
  u <- adult[seq_len(na)]
  z <- adult[na+seq_len(na)]
  first <- m-c0
  last <- z-u
  at_p12 <- paired_or_welch(early)
  at_adult <- paired_or_welch(adult)
  paired <- welch_limits(list(-first,last))
  free <- welch_limits(list(z,-u,-m,c0))
  stopifnot(abs(paired[1]-free[1])<1e-8)
  data.table(interaction=paired[1],low=paired[2],high=paired[3],df=paired[4],
          unpaired_low=free[2],unpaired_high=free[3],
          early=at_p12$estimate,early_low=at_p12$low,early_high=at_p12$high,
          adult=at_adult$estimate,adult_low=at_adult$low,adult_high=at_adult$high,
          early_min=min(first),early_max=max(first),adult_min=min(last),adult_max=max(last),
          crossed_min=min(last)-max(first),crossed_max=max(last)-min(first),p12_n=nr,adult_n=na)
}
# The fourteen analyses share one master roster. Zero outside a
# subgroup means no weight. A missing measured value within an
# eligible subgroup is handled separately in the calling analysis.
timing_weights <- function(d) {
  current <- as.data.table(tsv_decimal(file.path(timing_root,"timing_weights.tsv.gz")))
  previous <- as.data.table(tsv_decimal("29_k36/tables/splits/k36_all_weights.tsv.gz"))
  earlier <- previous[mode=="loc",.(population="primary",
       rule=ifelse(mark=="k36me2","earlier_di","earlier_tri"),landmark,upper=w_high,lower=w_low)]
  combined <- rbind(current,earlier)
  programs <- split(combined,by=c("population","rule"),sorted=TRUE)
  lapply(programs,function(w) {
    i <- match(w$landmark,d$landmark)
    stopifnot(!anyNA(i),!anyDuplicated(i))
    weights <- matrix(0,nrow(d),2L,dimnames=list(d$landmark,c("upper","lower")))
    weights[i,] <- as.matrix(w[,.(upper,lower)])
    stopifnot(all(abs(colSums(weights)-1)<1e-10))
    list(population=w$population[1L],rule=w$rule[1L],weights=weights)
  })
}
