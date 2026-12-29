# 47_progression/measurements.R
# Return a matrix in stable pool order and its identifiers. The
# companion signal allows prediction to distinguish the two chemical
# measurements even when one component barely varies among genes.
get_dna <- function(data,panel,metric) {
  ok <- data$populations[[panel]]
  if (metric=="share") ok <- ok & data$share_ok
  mc <- data$mc[ok,,drop=FALSE]
  hmc <- data$hmc[ok,,drop=FALSE]
  total <- mc+hmc
  values <- switch(metric,mc=mc,hmc=hmc,total=total,share=100*hmc/total)
  companion <- switch(metric,mc=hmc,hmc=mc,total=hmc,share=total)
  stopifnot(!is.null(values),all(is.finite(values)),all(is.finite(companion)))
  list(regions=data$regions[ok,,drop=FALSE],value=values,companion=companion)
}

# One row per gene, window or summit. Columns 1–4 and 5–8 are P12
# controls and mutants. Columns 9–12 and 13–16 are the adult groups.
# Sum the four percentages in pool order to keep tiny sign differences
# at the same threshold in analyses of measured zeros.
age_contrasts <- function(v) {
  four <- function(i) (v[,i]+v[,i+1]+v[,i+2]+v[,i+3])/4
  yc <- four(1)
  ym <- four(5)
  ac <- four(9)
  am <- four(13)
  y <- ym-yc
  a <- am-ac
  control1 <- (v[,9]+v[,11])/2
  control2 <- (v[,10]+v[,12])/2
  mutant1 <- (v[,13]+v[,15])/2
  mutant2 <- (v[,14]+v[,16])/2
  male <- (v[,11]+v[,12]+v[,15]+v[,16])/4
  female <- (v[,9]+v[,10]+v[,13]+v[,14])/4
  ans <- data.frame(yc,ym,ac,am,y,a,D=ac-yc,U=am-ym,interaction=a-y,
                    B1=mutant1-control1,B2=mutant2-control2,
                    ctrl_batch=control2-control1,mut_batch=mutant2-mutant1,
                    batch=(control2+mutant2-control1-mutant1)/2,sex=male-female)
  stopifnot(max(abs((ans$B1+ans$B2)/2-a))<1e-12,
            max(abs(ans$interaction-(ans$U-ans$D)))<1e-12)
  ans
}

# Pair one female and one male from every group. The adult halves
# follow processing batch. The 16 P12 assignments exhaust all ways to
# choose the first half, given the sex and genotype constraints.
age_halves <- function() {
  early <- expand.grid(mutM=0:1,mutF=0:1,ctrlM=0:1,ctrlF=0:1)
  halves <- lapply(seq_len(nrow(early)),function(i) {
    index <- c(1L,3L,5L,7L)+as.integer(early[i,4:1])
    first <- c(index,9L,11L,13L,15L)
    second <- setdiff(1:16,first)
    average <- function(ids) {
      w <- matrix(0,4,16,dimnames=list(c("yc","ym","ac","am"),NULL))
      w[cbind(rep(1:4,each=2),ids)] <- .5
      w
    }
    a <- average(first)
    b <- average(second)
    stopifnot(all(a*b==0),all(rowSums(a)==1),all(rowSums(b)==1))
    list(a,b)
  })
  halves
}
