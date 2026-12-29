# 29_contacts/partner_models.R
# Within-promoter regression. A new set of eligible rows is formed
# for each adjustment set before taking any promoter averages.
source("29_contacts/partner_scores.R")
model_signals <- c("me3_d","me3_c","e_me3_c","ub_c","ub_d","ac_c","ac_d","atac_c","atac_d",
  "pc_c","pc_d","k36me2_c","k36me2_d","k36me3_d","e_me3_d","ring_d","sum_c","sum_d","hmc_d")
reported <- c("me3_d","ac_d","ub_d","atac_d","pc_d","k36me2_d","e_me3_d","ring_d","sum_d")
responses <- c(channels,derived)
model_terms <- function(kind) {
  position <- c("lndist","distance2","right","gcproxy","ltss","lwid")
  if (kind=="P7") position <- c(position,"accessibility")
  baseline <- c(position,"me3_c","e_me3_c","ub_c","ac_c","atac_c")
  activity <- c(baseline,"ub_d","ac_d")
  extra <- c(activity,"atac_d","pc_c","pc_d","k36me2_c","k36me2_d","k36me3_d","e_me3_d")
  list(alone=character(),location=position,baseline=baseline,plus_activity=activity,expanded=extra,
       plus_ring_dna=c(extra,"ring_d","sum_c","sum_d","hmc_d"))
}
partner_design <- function(sites) {
  x <- copy(sites[,..model_signals])
  x[,lndist:=log2(sites$distance/1e5)]
  x[,distance2:=lndist^2]
  x[,right:=as.numeric(sites$right)]
  x[,gcproxy:=log2(1+sites$nref)]
  x[,ltss:=log2(1+sites$distance_tss)]
  x[,lwid:=log2(sites$pif_end-sites$pif_start)]
  x[,accessibility:=log2(1+sites$accessibility)]
  x
}
# A bin with m partners gets total weight one, so each row has
# weight 1/m and enters least squares divided by sqrt(m).
within_promoter <- function(values,cluster) {
  id <- match(cluster,unique(cluster))
  size <- tabulate(id)
  total <- rowsum(values,id,reorder=FALSE)
  deviation <- values-total[id,,drop=FALSE]/size[id]
  deviation/sqrt(size[id])
}
# The subtraction takes place after log2(1 + O/E) at each partner.
# The derivative also exists for an observed zero.
model_outcomes <- function(measured) {
  y <- log2(1+measured)
  extended <- array(NA_real_,c(dim(y)[1],length(responses),2L,6L),
                    dimnames=list(NULL,responses,age_levels,contact_samples))
  extended[,channels,,] <- y
  for (label in c("same","bait","partner"))
    extended[,paste0("relative_",label),,] <- y[,"oe",,]-y[,paste0("bg_",label),,]
  extended
}
# Return slopes for each predictor, outcome, age and library. A
# partial regression on the residual me3 predictor is an independent
# calculation of its multiple regression coefficient.
fit_within <- function(x,y) {
  factorization <- qr(x)
  stopifnot(factorization$rank==ncol(x))
  coefficients <- qr.coef(factorization,y)
  me3 <- x[,1L]
  if (ncol(x)>1L) me3 <- qr.resid(qr(x[,-1,drop=FALSE]),me3)
  partial <- as.numeric(crossprod(me3,y))/sum(me3^2)
  discrepancy <- abs(partial-coefficients[1,])
  stopifnot(all(discrepancy<=1e-9+1e-8*abs(coefficients[1,])))
  shape <- list(colnames(x),responses,age_levels,contact_samples)
  list(slopes=array(coefficients,lengths(shape),dimnames=shape),partial_error=max(discrepancy))
}
# A chromosome deletion removes complete promoter bins. All surviving
# residuals stay centered on exactly the same measured partners.
omit_chromosome <- function(x,y,chrom) {
  chromosomes <- sort(unique(chrom),method="radix")
  dimensions <- list(chromosomes,colnames(x),responses,age_levels)
  omitted <- array(NA_real_,lengths(dimensions),dimnames=dimensions)
  z <- array(y,c(nrow(y),length(responses),2L,6L))
  delta <- (z[,,,4]+z[,,,5]+z[,,,6]-z[,,,1]-z[,,,2]-z[,,,3])/3
  response <- matrix(delta,nrow=nrow(y))
  for (chr in chromosomes) {
    include <- chrom!=chr
    reduced <- qr(x[include,,drop=FALSE])
    stopifnot(reduced$rank==ncol(x))
    omitted[chr,,,] <- qr.coef(reduced,response[include,,drop=FALSE])
  }
  omitted
}
