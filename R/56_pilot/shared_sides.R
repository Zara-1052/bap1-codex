# 56_pilot/shared_sides.R
# Same-strand contrasts retain one site at a time. On two shared sides
# the external mean cancels. On just one it fixes the level to remove.
source("56_pilot/pilot_assays.R")
shared_cases <- c("gain","loss","gain_both","gain_neither","gain_ac_loss","loss_ac_loss")
shared_features <- c("intercept",pilot_features[-1])
shared_outcomes <- c("pilot","naive","level_removed","age","pseudo7","pseudo79",
                     "fixed_odds","fixed_odds_nano","coverage")
shared_modes <- c("same_observed","same_one","same_one_each","all_four","fully_paired_once")
pair_screens <- function(pair) paste0(1:2,3-pair)

# k is the difference in discordant probabilities divided by their sum.
# Under fixed strand odds the gap h at dyad mean t satisfies
# h/2 = k (t (1 - t) + h^2/4). Choose the root continuous at zero.
odds_balance <- function(p) {
  forward <- p[,1]*(1-p[,2])
  reverse <- p[,2]*(1-p[,1])
  stopifnot(min(forward+reverse)>0)
  (forward-reverse)/(forward+reverse)
}
fixed_gap <- function(k,t) {
  stopifnot(all(t>=0 & t<=1),all(abs(k)<=1))
  product <- t*(1-t)
  gap <- 4*k*product/(1+sqrt(pmax(0,1-4*k^2*product)))
  stopifnot(max(t+abs(gap)/2)<=1+1e-10,min(t-abs(gap)/2)>= -1e-10)
  gap
}
# Determine adult columns from the same donor roster used in 45a. Use
# independent pools of both sexes from the opposite adult batch.
other_adults <- function(panel,pair) {
  roster <- read.delim("45_acquisition/tables/libraries.tsv")
  stopifnot(identical(roster$sample_id,dimnames(panel$lab)[[2]]))
  other <- roster$stage=="adult" & roster$batch==3-pair
  estimate <- function(group) {
    i <- which(other & roster$condition==group)
    stopifnot(length(i)==2L,setequal(roster$sex[i],c("male","female")))
    (panel$lab[,i[1],"T"]+panel$lab[,i[2],"T"])/2
  }
  cbind(control=estimate("control"),mutant=estimate("mutant"))
}
pilot_pair <- function(pilot,pair,lab) {
  ids <- pilot_pairs[[pair]]
  stopifnot(identical(dimnames(pilot)[[2]],pilot_ids),all(pilot_batch[ids]==pair))
  n <- pilot[,ids,,"n"]
  rates <- 100*pilot[,ids,,"m"]/n
  common <- pmin(n[,1,],n[,2,])
  delta <- rates[,2,]-rates[,1,]
  side <- (common[,1]>0)-(common[,2]>0)
  baseline <- lab[,2]/100-lab[,1]/100
  adjusted <- single_strand(delta,common,100*baseline)
  naive <- single_strand(delta,common,numeric(nrow(n)))
  observed <- rowSums(common>0)
  masks <- list(same_observed=observed>0,same_one=observed==1L,
      same_one_each=observed>0 & maximum_count(n)==1L,all_four=observed==2L,
      fully_paired_once=rowSums(n==1L)==4L)
  stopifnot(identical(names(masks),shared_modes),all(is.finite(adjusted)==masks$same_observed),
            max(abs((naive-adjusted)-200*side*baseline),na.rm=TRUE)<1e-8)
  list(depth=n,rates=rates,common=common,mask=masks,side=side,adjusted=adjusted,naive=naive)
}

# Apply a single animal's availability to the same normal strand levels.
# Its unobserved measurements remain missing. The three choices of
# external level are the other age, 50%, and the other adult batch.
transfer_coverage <- function(measured,known,age,opposite,lab) {
  masked <- measured
  masked[!known,] <- 0L
  true_gap <- age[,1]-age[,2]
  age[masked==0] <- NA_real_
  prior <- ifelse(known,rowMeans(opposite),0)
  age_estimate <- single_strand(age,masked,prior)
  middle <- single_strand(age,masked,rep(50,nrow(age)))
  from_lab <- single_strand(age,masked,rowMeans(lab))
  side <- (masked[,1]>0)-(masked[,2]>0)
  list(keep=rowSums(masked)>0,side=side,age=age_estimate,middle=middle,lab=from_lab,
       age_error=age_estimate-true_gap,lab_error=from_lab-true_gap)
}
