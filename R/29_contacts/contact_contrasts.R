# 29_contacts/contact_contrasts.R
# Hi-C has independent groups of three controls and three mutants at
# each age. Group library summaries first, regardless of the number
# of bins contributing to one summary.
source("29_contacts/contact_grid.R")
contrast_fields <- c("control","mutant","effect","low","high","gt","lt","se","rank_p")
allocations <- t(combn(6L,3L))
# Welch interval for an arbitrary sum of independent three-animal
# group means. The supplied variances already include division by 3.
interval_half <- function(variance) {
  if (any(!is.finite(variance)) || sum(variance)==0) return(NA_real_)
  df <- sum(variance)^2/sum(variance^2/2)
  stats::qt(.975,df)*sqrt(sum(variance))
}
# Input order is ctrl_M1..M3 then mut_M1..M3. A missing log ratio
# removes that whole genotype comparison, never just one library.
contact_contrast <- function(y) {
  stopifnot(length(y)==6L)
  if (any(!is.finite(y))) return(setNames(rep(NA_real_,9L),contrast_fields))
  controls <- y[1:3]
  mutants <- y[4:6]
  delta <- mean(mutants)-mean(controls)
  v <- c(var(controls),var(mutants))/3
  se <- sqrt(sum(v))
  half <- if (se==0) 0 else interval_half(v)
  assigned <- matrix(y[allocations],ncol=3L)
  effects <- 2*rowMeans(assigned)-2*mean(y)
  p <- mean(abs(effects)>=abs(delta)-1e-10)
  differences <- outer(mutants,controls,"-")
  setNames(c(mean(controls),mean(mutants),delta,delta-half,delta+half,
             sum(differences>0),sum(differences<0),se,p),contrast_fields)
}
# Input rows are P13, adult. Contrast the two genotype effects directly,
# retaining a separate variance contribution for each of four groups.
contact_ages <- function(y) {
  stopifnot(identical(dim(y),c(2L,6L)))
  early <- contact_contrast(y[1,])
  adult <- contact_contrast(y[2,])
  delta <- unname(adult["effect"]-early["effect"])
  groups <- matrix(as.numeric(t(y)),nrow=3L)
  half <- interval_half(apply(groups,2L,var)/3)
  c(setNames(early,paste0("early_",contrast_fields)),setNames(adult,paste0("adult_",contrast_fields)),
    difference=delta,difference_low=delta-half,difference_high=delta+half)
}
