# 51_dyads/baseline.R
# Read positions in the order in which 51j measured them. A CpG
# belonging to two elements still occurs twice. Use 0 for center and
# 1 for flank, as in the original split definitions.
screen_panels <- c("atac_loss","atac_gain","ub_gain","ring_gain","ac_loss","frank_Late","frank_Early")
test_pools <- list(c(0L,1L),c(0L,3L),c(2L,1L),c(2L,3L))
load_windows <- function(panel) {
  files <- read.delim("51_dyads/tables/conditional_inputs.tsv")
  inputs <- files[files$panel==panel,]
  z <- lapply(seq_len(nrow(inputs)),function(i) {
    item <- inputs[i,]
    file <- file.path("51_dyads/matches",paste0(panel,"_",item$chrom,"_",item$window,".rds"))
    stopifnot(identical(digest::digest(file=file,algo="sha256"),item$sha256))
    d <- readRDS(file)
    stopifnot(length(d$dyad)==item$n_site,abs(sum(d$weight)-item$n)<1e-8)
    list(rates=d$rates,sites=data.frame(weight=d$weight,chr=match(item$chrom,autosomes),
       zone=as.integer(item$window=="flank"),center=d$region,dyad=d$dyad))
  })
  list(rates=do.call(rbind,lapply(z,"[[","rates")),sites=do.call(rbind,lapply(z,"[[","sites")))
}

# One control per batch for training. The complementary controls and
# both of their matched mutants estimate the effect. Raw effect units
# are points. Odds calculations use products of fractions.
site_metrics <- function(rates,pair) {
  i <- pair+1L
  training <- setdiff(1:4,i)
  stopifnot(length(training)==2,all(i%%2==training%%2) || setequal(i%%2,training%%2))
  m <- rates[,seq(17,31,2)]/10
  h <- rates[,seq(18,32,2)]/10
  m0 <- m[,i]
  h0 <- h[,i]
  m1 <- m[,i+4]
  h1 <- h[,i+4]
  dm <- m1-m0
  dh <- h1-h0
  ds <- dm+dh
  base_m <- rowMeans(m[,training])
  base_h <- rowMeans(h[,training])
  s0 <- (m0+h0)*.01
  s1 <- (m1+h1)*.01
  cbind(train_S=base_m+base_h,train_H=base_h,
        ctrl_S=rowMeans(m0)+rowMeans(h0),ctrl_H=rowMeans(h0),ctrl_M=rowMeans(m0),
        S=rowMeans(ds),H=rowMeans(dh),M=rowMeans(dm),M2=dm[,1]*dm[,2],
        H2=dh[,1]*dh[,2],S2=ds[,1]*ds[,2],MH=(dm[,1]*dh[,2]+dm[,2]*dh[,1])/2,
        Sgain=rowMeans(s1*(1-s0[,2:1])),Sloss=rowMeans(s0*(1-s1[,2:1])),
        Hgain=rowMeans(h1*m0[,2:1])*.0001,Hloss=rowMeans(h0*m1[,2:1])*.0001)
}

# The assay grid gives 20 steps per point in a two-library average.
# Assign right-open intervals from the integer grid to avoid binary
# rounding at a boundary. Joint M,H classes include a final 100% cell.
baseline_group <- function(x,rule) {
  s <- round(x[,"train_S"]*20)
  h <- round(x[,"train_H"]*20)
  m <- s-h
  switch(rule,raw=rep(0,nrow(x)),S1=s%/%20,S5=s%/%100,S10=s%/%200,S2.5=s%/%50,
    MH10=(m%/%200)*11+h%/%200,MH5=(m%/%100)*21+h%/%100,MH2.5=(m%/%50)*41+h%/%50,
    S2.5_H5=(s%/%50)*21+h%/%100,S1_H1=(s%/%20)*101+h%/%20,
    stop("Unknown stratum ",rule))
}

# Fill unrepresented groups with zero for the additive numerators
# before normalizing by support. Group indices are one based.
by_index <- function(values,index,size) {
  out <- matrix(0,size,ncol(values),dimnames=list(NULL,colnames(values)))
  n <- rowsum(values,index,reorder=FALSE)
  out[as.integer(rownames(n)),] <- n
  out
}
index_sum <- function(x,index,size) drop(by_index(matrix(x,ncol=1),index,size))

# Retain the same weights for the genomic omissions. Two products
# have to be positive before forming a ratio. The two estimable arms
# are coded 0 and 1. All other rows have zero weight.
weighted_arms <- function(x,chr,arm,weight,mass) {
  ans <- list()
  for (side in 0:1) {
    keep <- which(arm==side & weight>0)
    parts <- by_index(cbind(weight=weight[keep],x[keep,,drop=FALSE]*weight[keep]),chr[keep],19L)
    sums <- omit_sum(parts)
    denominator <- sums[,"weight"]
    stopifnot(min(denominator)>0,abs(denominator[1]-mass)<1e-7*mass)
    y <- sums[,-1]/denominator
    if (min(y[,c("Sgain","Sloss")])>0)
      y <- cbind(y,log_SU=log2(y[,"Sgain"]/y[,"Sloss"]))
    if (min(y[,c("Hgain","Hloss")])>0)
      y <- cbind(y,log_HM=log2(y[,"Hgain"]/y[,"Hloss"]))
    stopifnot(max(abs(y[,"M"]+y[,"H"]-y[,"S"]))<1e-7,
              max(abs(y[,"M2"]+2*y[,"MH"]+y[,"H2"]-y[,"S2"]))<1e-7)
    ans[[side+1L]] <- y
  }
  common <- intersect(colnames(ans[[1]]),colnames(ans[[2]]))
  a <- ans[[1]][,common,drop=FALSE]
  b <- ans[[2]][,common,drop=FALSE]
  delta <- a-b
  dropped <- delta[-1,,drop=FALSE]
  hw <- qt(.975,18)*sqrt(18/19*colSums(sweep(dropped,2,colMeans(dropped))^2))
  data.frame(metric=common,first=a[1,],second=b[1,],value=delta[1,],lo=delta[1,]-hw,hi=delta[1,]+hw,
       omit_min=apply(dropped,2,min),omit_max=apply(dropped,2,max),row.names=NULL)
}
