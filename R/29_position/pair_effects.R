# 29_position/pair_effects.R
# First assign a percentage to one actual pair. Only then
# average over splits, using a fixed total mass for the gene.
source("29_position/pair_matching.R")
pair_prefix <- function(stage) file.path(position_root,paste0("pair_shares_",stage,"_"))
# One selected gene row per split. In the observed-only
# sensitivity remove missing pairs before renormalizing each
# split, leaving the 36 splits with equal total influence.
pair_mass <- function(weight,split,complete=NULL) {
  w <- weight/36
  if (!is.null(complete)) {
    w <- w*complete
    remaining <- as.vector(rowsum(w,split))
    stopifnot(length(remaining)==36L,min(remaining)>0)
    w <- w/(remaining[split+1L]*36)
  }
  stopifnot(max(abs(rowsum(w,split)-1/36))<1e-10)
  w
}
# Gene probabilities and library means are conditional on
# their positive mass. A zero-mass gene contributes nothing.
per_gene <- function(y,w,index) {
  mass <- as.vector(rowsum(w,index))
  means <- rowsum(y*w,index)
  use <- mass>0
  means[use,] <- means[use,,drop=FALSE]/mass[use]
  stopifnot(max(abs(means[!use,,drop=FALSE]),0)==0,abs(sum(mass)-1)<1e-9)
  list(level=means,mass=mass)
}
fit_pairs <- function(y,w,index,meta,genes,draws) {
  profile <- per_gene(y,w,index)
  fit <- fraction_fit(profile$level,profile$mass,meta,draws,genes$chrom)
  stopifnot(max(abs(fit$samples-colSums(y*w)))<1e-9)
  list(fit=fit,profile=profile$level)
}
# The change due to additional matching is a paired comparison
# at every library and in every chromosome resample. There is
# no separate marginal mean or Welch interval in this age fit.
compare_match <- function(current,before,meta) {
  y <- current$samples-before$samples
  x <- library_design(meta)
  model <- lm.fit(x,y)
  df <- model$df.residual
  variance <- solve(crossprod(x))[ncol(x),ncol(x)]*sum(model$residuals^2)/df
  n <- nrow(meta)%/%2L
  a <- y[seq_len(n)]
  b <- y[n+seq_len(n)]
  estimate <- mean(b-a)
  stopifnot(variance>0,abs(estimate-tail(model$coefficients,1L))<1e-8,
        abs(estimate-current$row$estimate+before$row$estimate)<1e-8)
  margin <- qt(.975,df)*sqrt(variance)
  difference <- current$genome-before$genome
  bounds <- probability_limits(difference)
  row <- data.table(estimate,variance,df=as.numeric(df),low=estimate-margin,high=estimate+margin,
              chr_low=bounds[1L],chr_high=bounds[2L])
  list(row=row,genome=difference,groups=list(a,b),samples=y,design=x)
}
