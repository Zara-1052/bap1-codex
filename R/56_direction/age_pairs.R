# 56_direction/age_pairs.R
# One set of positions in all four animals. The two groups are young
# and old in the He study or control and conditional knockout in Li.
source("56_direction/paired_counts.R")
paired_stages <- c("WGBS","TAB","Li39")
common_count_fields <- c("p_more","p_less","p_equal","q_more","q_less","q_equal")
same_site_rules <- c("1","3","5","nano","no_high","equalize")

# Put technical replicates together before calculating a rate in each
# animal. The pilot file order is C1,C2,M2,M1. Reorder only when an
# endpoint compares matched control and mutant animals in the same batch.
study_animals <- function(panel,stage) {
  x <- paired_calls(stage)
  if (stage=="pilot") {
    stopifnot(identical(dimnames(x)[[2]],pilot_ids))
    x <- x[,c(1L,2L,4L,3L),,]
  }
  p <- per_animal(x)
  p$eligible <- if (stage %in% c("WGBS","TAB")) panel$exact else rep(TRUE,length(panel$pos))
  p
}
study_support <- function(panel,study) {
  n <- study$depth
  low <- minimum_count(n)
  high <- maximum_count(n)
  both <- study$eligible & low>0
  similar <- maximum_count(pmax(n[,,1],n[,,2])-2*pmin(n[,,1],n[,,2]))<=0
  list("1"=both,"3"=both & low>=3,"5"=both & low>=5,nano=both & panel$nano_main,
       no_high=both & high<=30,equalize=both & similar)
}

# Compare equal-weight animal averages for the two stages. The probability
# of drawing one modified, one unmodified strand is calculated separately
# in each mouse before averaging. These products assume independent draws.
two_animal_means <- function(z) cbind((z[,1]+z[,2])/2,(z[,3]+z[,4])/2)
age_terms <- function(v,n) {
  stopifnot(all(is.finite(v)),min(v)>=0,max(v)<=1,min(n)>0)
  a <- v[,,1]
  b <- v[,,2]
  high <- two_animal_means(a)
  low <- two_animal_means(b)
  gap <- 100*(high-low)
  average <- 50*(high+low)
  individual <- 100*(a-b)
  levels <- 50*(a+b)
  forward <- two_animal_means(a*(1-b))
  reverse <- two_animal_means((1-a)*b)
  stopifnot(max(abs(gap-100*(forward-reverse)))<1e-9)
  greater <- high>low+1e-11
  less <- low>high+1e-11
  tie <- !greater & !less
  depths <- two_animal_means(n[,,1]-n[,,2])
  mean_depth <- two_animal_means((n[,,1]+n[,,2])/2)
  cbind(early_mean=average[,1],late_mean=average[,2],change=average[,2]-average[,1],
   early_gap=gap[,1],late_gap=gap[,2],difference=gap[,2]-gap[,1],
   early_hi=100*high[,1],late_hi=100*high[,2],hi_difference=100*(high[,2]-high[,1]),
   early_lo=100*low[,1],late_lo=100*low[,2],lo_difference=100*(low[,2]-low[,1]),
   change_extremes=abs(gap[,2]-gap[,1])>=10-1e-7,
   p1_gap=individual[,1],p2_gap=individual[,2],q1_gap=individual[,3],q2_gap=individual[,4],
   p1_level=levels[,1],p2_level=levels[,2],q1_level=levels[,3],q2_level=levels[,4],
   p_more=greater[,1],p_less=less[,1],q_more=greater[,2],q_less=less[,2],p_equal=tie[,1],q_equal=tie[,2],
   p_depth_diff=depths[,1],q_depth_diff=depths[,2],p_mean_depth=mean_depth[,1],q_mean_depth=mean_depth[,2],
   p_forward=forward[,1],p_reverse=reverse[,1],q_forward=forward[,2],q_reverse=reverse[,2],
   cross_early=forward[,1]*reverse[,2],cross_late=forward[,2]*reverse[,1])
}
# Reconstruct the full estimates and the 19 matched genomic omissions.
# A rare empty chromosome contributes zero numerator and denominator.
screen_totals <- function(z,fields) {
  sums <- setNames(lapply(age_screens,function(screen) {
    rows <- z[as.character(z$screen)==screen,]
    jack_totals(fill_autosomes(rows,fields))
  }),age_screens)
  sums
}
screen_interval <- function(values) {
  result <- fold_interval(values)
  names(result)[4:6] <- c("hi","split_low","split_high")
  result
}
