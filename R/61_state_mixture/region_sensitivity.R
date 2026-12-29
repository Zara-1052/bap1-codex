# 61_state_mixture/region_sensitivity.R
# How much of a ratio reflects clustering, repeated direction or one element?

# Give each 25 kb or 100 kb genomic bin the same total weight within a group.
region_mean <- function(x,signal,i,width) {
  if (width==501L) return(list(mean=colMeans(signal[i,]),units=length(i)))
  code <- paste(x$chrom[i],x$center[i]%/%width)
  freq <- table(code)
  weight <- 1/as.numeric(freq[code])
  list(mean=colSums(signal[i,]*weight)/sum(weight),units=length(freq))
}
region_ratio <- function(x,signal,i,j,width=501L) {
  a <- region_mean(x,signal,i,width)
  b <- region_mean(x,signal,j,width)
  estimate <- library_effect(log2(a$mean/b$mean))
  data.frame(unit=width,n1=length(i),n2=length(j),units_a=a$units,units_b=b$units,estimate,
             omit_min=NA_real_,omit_max=NA_real_)
}
leave_one_element <- function(signal,i,j) {
  a <- colSums(signal[i,])
  b <- colSums(signal[j,])
  remaining <- function(totals,indices) sweep(-signal[indices,],2,totals,"+")/(length(indices)-1L)
  inside <- sweep(remaining(a,i),2,b/length(j),"/")
  outside <- 1/sweep(remaining(b,j),2,a/length(i),"/")
  values <- library_effect(log2(rbind(inside,outside)),exact=FALSE)$effect
  range(values)
}

# A zero is not counted as evidence for either direction. For the depth
# sensitivity require the threshold in both collections separately.
element_signs <- function(i,signal,counts) {
  z <- signal[i,]
  change <- vapply(pool_rows,function(j)
    rowMeans(z[,j[mutant[j]]])-rowMeans(z[,j[!mutant[j]]]),numeric(length(i)))
  total <- vapply(pool_rows,function(j) rowSums(counts[i,j]),numeric(length(i)))
  pooled <- rowMeans(z[,mutant])-rowMeans(z[,!mutant])
  do.call(rbind,lapply(c(0L,10L),function(minimum) {
    use <- total[,1]>=minimum & total[,2]>=minimum
    a <- change[use,1]
    b <- change[use,2]
    tab <- data.frame(required=minimum,n_total=length(i),n=sum(use),
      both_up=sum(a>0 & b>0),both_down=sum(a<0 & b<0),discordant=sum(a*b<0),
      zero_at_least_once=sum(a==0 | b==0),neither_collection_detected=sum(rowSums(total[use,])==0),
      pooled_up=sum(pooled[use]>0),pooled_down=sum(pooled[use]<0),
      median_difference=median(pooled[use]),mean_normal_control=mean(z[use,!mutant]),
      mean_normal_mutant=mean(z[use,mutant]))
    stopifnot(with(tab,both_up+both_down+discordant+zero_at_least_once==n))
    tab
  }))
}

# The sign reassignments use a separate numerical tie threshold of 1e-12.
# The original labels must recover the direct sign tally for both directions.
sign_frequency <- function(x,signal,i,sign) {
  shifts <- lapply(pool_rows,function(j) signal[i,j]%*%t(2*assignments[,j]))
  same <- sign*shifts$March>1e-12 & sign*shifts$July>1e-12
  chosen <- same[,observed_assignment]
  omit <- vapply(autosomes,function(chr) mean(chosen[x$chrom[i]!=chr]),0)
  list(n=length(i),hit=sum(chosen),rate=mean(chosen),omit=omit,permutation=colMeans(same))
}
compare_frequency <- function(a,b) {
  stopifnot(min(a$omit,b$omit,a$hit,b$hit)>0)
  difference <- a$rate-b$rate
  ratio <- a$rate/b$rate
  gap <- chromosome_interval(difference,a$omit-b$omit)
  bounds <- chromosome_interval(log(ratio),log(a$omit/b$omit))
  reassigned <- a$permutation-b$permutation
  stopifnot(abs(reassigned[observed_assignment]-difference)<1e-12)
  data.frame(n_a=a$n,n_b=b$n,count_a=a$hit,count_b=b$hit,rate_a=a$rate,rate_b=b$rate,
    gap=difference,lo=gap$chr_lo,hi=gap$chr_hi,rate_ratio=ratio,ratio_lo=exp(bounds$chr_lo),
    ratio_hi=exp(bounds$chr_hi),permutations=sum(abs(reassigned)>=abs(difference)-1e-10))
}
