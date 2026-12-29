# 65_methylation_context/information.R
# Relate the number of covered CpGs, the number of classified calls and
# the two uncertainty estimates. Four pools contribute to each genotype.
source("65_methylation_context/context_inputs.R")
average_four <- function(x) {
  stopifnot(ncol(x)==4L)
  (((x[,1]+x[,2])+x[,3])+x[,4])/4
}
pool_contrast <- function(fraction,v) {
  100*(average_four(fraction[,v>0])-average_four(fraction[,v<0]))
}
# Compare the null binomial standard error at the combined proportion
# with the moderated pool-level estimate. The balanced design gives
# 1/4 + 1/4 for the variance of the difference in means.
error_scales <- function(success,n,genotype,model) {
  p <- rowSums(success)/rowSums(n)
  control <- rowSums(n[,genotype<0])
  mutant <- rowSums(n[,genotype>0])
  binomial <- 100*sqrt(p*(1-p)*(1/control+1/mutant))
  pool <- sqrt(model$s2post)*sqrt(.5)
  ratio <- pool/binomial
  # Approximate separation for alpha .001, two-sided, 80% power.
  k <- qnorm(.0005,lower.tail=FALSE)+qnorm(.2,lower.tail=FALSE)
  multiplier <- qt(.0005,model$df,lower.tail=FALSE)+qt(.2,model$df,lower.tail=FALSE)
  list(binomial=binomial,pool=pool,
       summary=c(median_se_binom_pp=median(binomial,na.rm=TRUE),median_se_pool_pp=median(pool,na.rm=TRUE),
                 median_se_ratio=median(ratio[is.finite(ratio)]),
                 median_mde_binom_pp_a001=median(k*binomial,na.rm=TRUE),
                 median_mde_pool_pp_a001=median(multiplier*pool,na.rm=TRUE)))
}
# Preserve the original text boundary for the historical calculation.
significant_digits <- function(x,n) {
  ok <- is.finite(x)
  x[ok] <- as.numeric(sprintf(paste0("%.",n,"g"),x[ok]))
  x
}
lab_probabilities <- function(d,mark) {
  p <- significant_digits(d[[paste0(mark,"_p")]],12L)
  auto <- d$Chromosome %in% autosomes
  archive <- significant_digits(d[[paste0(mark,"_q")]],12L)
  q <- p.adjust(p[auto],"BH")
  stopifnot(all((q<.05)==(d[[paste0(mark,"_qauto")]][auto]<.05)),
            all((archive<.05)==(d[[paste0(mark,"_q")]]<.05)))
  list(archive=archive,auto=q)
}
