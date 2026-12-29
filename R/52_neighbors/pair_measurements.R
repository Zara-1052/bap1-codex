# 52_neighbors/pair_measurements.R
# A test contains two adult sex/batch strata. Other controls select
# the positions. The integer codes here are one based, F1 F2 M1 M2.
tests <- list(B1F_B2F=c(1,2),B1F_B2M=c(1,4),B1M_B2F=c(3,2),B1M_B2M=c(3,4),
              batch1=c(1,3),batch2=c(2,4))
metrics <- c("WT_train_S","WT_train_h","WT_train_share","WT_adult_S","mut_adult_S","WT_adult_M",
     "WT_adult_H","adult_S","adult_M","adult_H","adult_unresolved","WT_P12_S","WT_P12_H",
     "P12_S","P12_M","P12_H","interaction_S","control_age_S","WT_depth","mut_depth",
     "WT_other","mut_other","GC_102","CG_102","distance")

# Unmodified C plus all modified C supplies the denominator. Other
# aligned calls are described separately as a percentage of num_total.
raw_percent <- function(d) {
  y <- d$counts
  n <- y[,,3]+y[,,4]
  rate <- function(x,denominator) {
    valid <- denominator>0
    out <- matrix(NA_real_,nrow(x),ncol(x))
    out[valid] <- 100*x[valid]/denominator[valid]
    out
  }
  list(m=rate(y[,,1],n),h=rate(y[,,2],n),s=rate(y[,,3],n),n=n,complete=rowSums(n>0)==16,
       other=rate(y[,,5]-n,y[,,5]),minimum=do.call(pmin,as.data.frame(n[,9:16])))
}

# The share uses classified M plus H, whereas the training S and
# the adult response S include every modified call. A four-library
# sum is accumulated in reported order for strict calipers.
responses <- function(d,raw,test) {
  evaluate <- 8L+test
  baseline <- setdiff(9:12,evaluate)
  stopifnot(!length(intersect(evaluate,baseline)),length(baseline)==2)
  average <- function(i) {
    pool_mean <- function(y) Reduce("+",as.data.frame(y[,i,drop=FALSE]))/length(i)
    cbind(M=pool_mean(raw$m),H=pool_mean(raw$h),S=pool_mean(raw$s))
  }
  reference <- average(baseline)
  control <- average(evaluate)
  mutant <- average(evaluate+4L)
  early_ctrl <- average(1:4)
  early <- average(5:8)-early_ctrl
  adult <- mutant-control
  typed <- reference[,"M"]+reference[,"H"]
  share <- 100*(reference[,"H"]/ifelse(typed>0,typed,NA_real_))
  values <- cbind(reference[,"S"],reference[,"H"],share,control[,"S"],mutant[,"S"],
          control[,"M"],control[,"H"],adult[,"S"],adult[,"M"],adult[,"H"],
          adult[,"S"]-adult[,"M"]-adult[,"H"],early_ctrl[,"S"],early_ctrl[,"H"],
          early[,"S"],early[,"M"],early[,"H"],adult[,"S"]-early[,"S"],control[,"S"]-early_ctrl[,"S"],
          rowMeans(raw$n[,evaluate]),rowMeans(raw$n[,evaluate+4]),
          rowMeans(raw$other[,evaluate]),rowMeans(raw$other[,evaluate+4]),d$gc*100/102,d$cg)
  colnames(values) <- head(metrics,-1)
  valid <- raw$complete & is.finite(share) & reference[,"S"]>=10 & reference[,"S"]<90 & d$ambig==0
  list(values=values,valid=valid)
}

# Enumerate each unordered pair exactly once within a summit. A site
# shared between two elements can have a different partner in each.
candidate_pairs <- function(center,dyad) {
  index <- order(center,dyad,method="radix")
  r <- center[index]
  n <- rle(r)$lengths
  remaining <- rep(cumsum(n),n)-seq_along(r)
  first <- rep(seq_along(r),remaining)
  second <- first+sequence(remaining)
  a <- index[first]
  b <- index[second]
  stopifnot(length(a)==sum(as.double(n)*(n-1)/2),all(center[a]==center[b]),all(dyad[a]<dyad[b]))
  list(a=a,b=b)
}

# Choose pairs using only control levels and covariate restrictions.
# A and B are the higher and lower share positions, independent of
# genomic left/right order. Distance here is measured in bp.
select_pairs <- function(d,high,low,center,x,depth) {
  a <- d$pos[high]-center
  b <- d$pos[low]-center
  gap <- abs(a-b)
  near <- gap<=200
  strict <- depth[high]>=10 & depth[low]>=10
  enough <- depth[high]>=5 & depth[low]>=5
  difference <- function(name) abs(x[high,name]-x[low,name])
  timing <- difference("WT_P12_S")<=5 & difference("WT_P12_H")<=5
  tight <- difference("WT_train_S")<=2.5
  composition <- difference("GC_102")<10 & difference("CG_102")<=2
  motif <- d$context[high]==d$context[low]
  list(all_distance=rep(TRUE,length(high)),near200=near,near50=gap<=50,far500=gap>500,
       near_inward=near & abs(a)<abs(b),near_outward=near & abs(a)>abs(b),
       min5=near & enough,min10=near & strict,ctrl_tight=near & tight,matched_early=near & timing,
       matched_local=near & composition,same_tetranucleotide=near & motif,
       matched_many=near & enough & tight & timing & composition,cross_center=a*b<0,near100=gap<=100)
}
