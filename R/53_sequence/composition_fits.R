# 53_sequence/composition_fits.R
# The site-weighted and opportunity-weighted equations use different
# denominators. Reconstruct both symmetric design matrices before solving.
source("53_sequence/amount_share.R")
source("45_acquisition/genomic_intervals.R")
all_components <- c(components,individual_terms)
models_composition <- c("common","formation")
group_pairs <- data.frame(group=c("loss","loss","loss_far","loss_P20","gain_both","loss_ac_loss",
                                  "loss_P20_restored"),
      other=c("stable","gain","stable_far","stable_P20","gain_neither","gain_ac_loss","stable_P20_restored"))
unpack_moments <- function(row) {
  symmetric <- function(z) {
    x <- matrix(0,p,p,dimnames=list(chemical_features,chemical_features))
    x[upper] <- z
    x[upper[,2:1]] <- z
    x
  }
  i <- length(profile_details)
  n <- nrow(upper)
  ordinary <- symmetric(row[i+seq_len(n)])
  opportunity <- symmetric(row[i+n+seq_len(n)])
  i <- i+2L*n
  outcomes <- matrix(row[i+seq_len(8L*p)],nrow=p,byrow=TRUE)
  single <- matrix(row[i+8L*p+seq_len(4L*p)],nrow=p,byrow=TRUE)
  y <- cbind(outcomes,single)
  dimnames(y) <- list(chemical_features,all_components)
  list(ordinary=ordinary,opportunity=opportunity,y=y)
}
composition_fit <- function(row,model) {
  m <- unpack_moments(row)
  features <- model_terms[[model]]
  estimates <- matrix(NA_real_,length(features),length(all_components),dimnames=list(features,all_components))
  columns <- list(ordinary=c(1:4,9:12),opportunity=5:8)
  for (name in names(columns)) {
    j <- columns[[name]]
    x <- m[[name]][features,features]
    condition <- kappa(x,exact=TRUE)
    if (!is.finite(condition) || condition>1e5) stop("Unstable ",model," fit at ",condition)
    estimates[,j] <- solve(x,m$y[features,j])
  }
  stopifnot(max(abs(estimates[,2]-estimates[,3]-estimates[,4]))<2e-8,
            max(abs(estimates[,6]-estimates[,7]-estimates[,8]))<2e-8,
            max(abs(estimates[,1:2]-(estimates[,9:10]+estimates[,11:12])/2))<2e-8)
  estimates
}
# A missing chromosome contributes zero. For each screen, return the
# full fit and the 19 sums after dropping the same chromosome for all
# sample columns. Window and dyad counts must agree across the pair.
sum_composition <- function(records,rows,samples) {
  d <- records$meta[rows, ]
  y <- records$values[rows, ,drop=FALSE]
  sums <- array(0,c(ncol(y),length(samples),20,4),dimnames=list(NULL,samples,c("full",autosomes),age_screens))
  support <- array(0,c(2,20,4))
  for (i in 1:4) for (j in seq_along(samples)) {
    use <- which(d$split==age_screens[i] & d$sample==samples[j])
    loc <- match(d$chrom[use],autosomes)
    stopifnot(!anyDuplicated(loc))
    fill <- matrix(0,19,ncol(y)+2L)
    fill[loc, ] <- cbind(d$windows[use],d$dyads[use],y[use, ,drop=FALSE])
    omitted <- t(jack_totals(fill))
    if (j==1L) support[, ,i] <- omitted[1:2, ] else stopifnot(all(support[, ,i]==omitted[1:2, ]))
    sums[,j, ,i] <- omitted[-(1:2), ]
  }
  list(support=support,sums=sums)
}
fit_composition_array <- function(sums,model) {
  values <- array(NA_real_,c(length(model_terms[[model]]),length(all_components),dim(sums)[2:4]),
                    dimnames=c(list(model_terms[[model]],all_components),dimnames(sums)[2:4]))
  for (i in 1:4) for (j in 1:20) for (k in seq_len(dim(sums)[2]))
    values[, ,k,j,i] <- composition_fit(sums[,k,j,i],model)
  values
}
# Match chromosomes before forming the effect and average the four
# screen choices last. For He, only an age contrast is available.
composition_estimates <- function(header,model,values) {
  split <- lapply(seq_len(dim(values)[3]),function(j) values[, ,j, , ])
  names(split) <- dimnames(values)[[3]]
  if (length(split)==2L) split$He_age <- split[[2]]-split[[1]] else {
    split$P12 <- split[[2]]-split[[1]]
    split$adult <- split[[4]]-split[[3]]
    split$normal <- split[[3]]-split[[1]]
    split$mut_age <- split[[4]]-split[[2]]
    split$interaction <- split$adult-split$P12
  }
  curves <- lapply(names(split),function(effect) {
    z <- split[[effect]]
    pooled <- rowMeans(z,dims=3L)
    deviation <- sweep(pooled[, ,-1],1:2,rowMeans(pooled[, ,-1],dims=2))
    margin <- qt(.975,18)*sqrt(18/19*rowSums(deviation^2,dims=2))
    full <- pooled[, ,1]
    low <- pmin(z[, ,1,1],z[, ,1,2],z[, ,1,3],z[, ,1,4])
    high <- pmax(z[, ,1,1],z[, ,1,2],z[, ,1,3],z[, ,1,4])
    data.frame(effect,feature=rep(model_terms[[model]],each=length(all_components)),component=all_components,
        value=as.vector(t(full)),lo=as.vector(t(full-margin)),hi=as.vector(t(full+margin)),
        split_low=as.vector(t(low)),split_high=as.vector(t(high)),header,model,row.names=NULL)
  })
  dplyr::bind_rows(curves)
}
