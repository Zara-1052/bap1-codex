# 58_evoc/product_shares.R
source("58_evoc/paired_assays.R")
source("58_evoc/side_intervals.R")
sides <- c("favored","other","gap","mean")
share_types <- c("H_per_T","M_per_T","untyped_per_T","H_per_assigned")

# Each row summarizes the weights on a given set of dyads. Repeat
# the effective size test with each autosome left out in turn.
weight_support <- function(chrom,w) {
  totals <- omit_sums(chrom,cbind(w,w^2,as.numeric(w>0)))
  stopifnot(min(totals[,1:2])>0)
  ess <- totals[,1]^2/totals[,2]
  data.frame(n=length(w),positive=totals[1,3],weight_sum=totals[1,1],effective=ess[1],
             least_omitted=min(totals[,1]),smallest_effective=min(ess),row.names=NULL)
}
# Input dimensions are dyad × pool × ordered side × chemical form.
# The four pools are P12 control, P12 mutant, adult control and adult
# mutant. Replace one factor in the product by its component. No
# division at an unmodified dyad or imputation of a share is needed.
share_changes <- function(chrom,y,chemical,across) {
  t <- if (chemical=="H_per_assigned") y[,,,"M"]+y[,,,"H"] else y[,,,"T"]
  component <- sub("_per_.*","",chemical)
  s <- y[,,,component]
  stopifnot(all(s>=0),all(s<=t+1e-12))
  paired <- t[,,1]*t[,,2]
  early <- paired[,1]*paired[,2]
  adult <- paired[,3]*paired[,4]
  weights <- if (across) list(both=early*adult) else list(P12=early,adult=adult)
  support <- dplyr::bind_rows(lapply(weights,function(w) weight_support(chrom,w)),.id="stage")
  # The other genotype contributes both strands. The other age
  # contributes four more factors only in the both-age analysis.
  level <- array(0,c(20,4,2))
  for (i in 1:4) {
    partner <- c(2,1,4,3)[i]
    factor <- paired[,partner]
    if (across) factor <- factor*(if (i<3) adult else early)
    weight <- if (across) weights$both else if (i<3) early else adult
    numerator <- s[,i,]*t[,i,2:1]*factor
    positive <- t[,i,]>0
    divided <- (weight*s[,i,])[positive]/t[,i,][positive]
    stopifnot(max(abs(divided-numerator[positive]))<1e-12,all(numerator[!positive]==0))
    level[,i,] <- 100*omit_sums(chrom,numerator)/omit_sums(chrom,weight)[,1]
  }
  k <- if (across) 1:9 else 1:6
  first <- normal_changes(level[,,1])[,k]
  second <- normal_changes(level[,,2])[,k]
  raw <- cbind(first,second,first-second,(first+second)/2)
  tag <- data.frame(effect=rep(development_terms[k],4),endpoint=rep(sides,each=length(k)))
  list(tags=tag,values=raw,support=support)
}
# A constant conditional H share forces Tc*Hm − Tm*Hc to vanish
# on each physical strand. Weight by the other control strand's T.
# Common proportional scaling of T or 1−T imposes different identities.
share_residuals <- function(chrom,y) {
  terms <- support <- list()
  for (i in c(1,3)) {
    age <- if (i==1) "P12" else "adult"
    ctrl <- y[,i,,"T"]
    mut <- y[,i+1,,"T"]
    hc <- y[,i,,"H"]
    hm <- y[,i+1,,"H"]
    weight <- ctrl[,1]*ctrl[,2]
    excess <- (ctrl*hm-mut*hc)*ctrl[,2:1]
    v <- 100*omit_sums(chrom,excess)/omit_sums(chrom,weight)[,1]
    conditional <- four_sides(v[,1],v[,2])
    colnames(conditional) <- paste0("conditional_H_residual_",sides)
    support[[age]] <- weight_support(chrom,weight)
    proportional <- sapply(0:1,function(boundary) {
      a <- rowMeans(abs(ctrl-boundary))
      b <- rowMeans(abs(mut-boundary))
      h1 <- (mut[,1]-mut[,2])*a
      h0 <- (ctrl[,1]-ctrl[,2])*b
      determinant <- (mut[,1]-boundary)*(ctrl[,2]-boundary)-(mut[,2]-boundary)*(ctrl[,1]-boundary)
      stopifnot(max(abs(determinant*(1-2*boundary)-(h1-h0)))<1e-12)
      sums <- omit_sums(chrom,cbind(h1,h0,a))
      100*(sums[,1]-sums[,2])/sums[,3]
    })
    colnames(proportional) <- c("proportional_T","proportional_unmodified")
    terms[[age]] <- cbind(conditional,proportional)
  }
  tag <- data.frame(effect=rep(names(terms),each=6),endpoint=rep(colnames(terms[[1]]),2))
  list(tags=tag,values=do.call(cbind,terms),support=dplyr::bind_rows(support,.id="stage"))
}
