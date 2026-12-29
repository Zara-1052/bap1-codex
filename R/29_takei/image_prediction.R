# 29_takei/image_prediction.R
# Chromosome-held-out prediction used for the region, summit,
# granule-subgroup and matched-depth analyses.
source("29_takei/site_profiles.R")
prediction_chromosomes <- paste0("chr",1:19)

# Standardize using the training rows only. Fit a ridge penalty of
# 0.03 times their number to all slopes, with an unpenalized intercept.
# The output matrix has one row per test region and column per response.
ridge_prediction <- function(x,y,train,test,penalty=.03) {
  stopifnot(!any(train & test),sum(train)>0L,sum(test)>0L,nrow(x)==nrow(y))
  a <- x[train,,drop=FALSE]
  b <- x[test,,drop=FALSE]
  mean_x <- colMeans(a)
  centered <- sweep(a,2L,mean_x,"-")
  deviation <- sqrt(colMeans(centered^2))
  deviation[deviation==0] <- 1
  z <- sweep(centered,2L,deviation,"/")
  future <- sweep(sweep(b,2L,mean_x,"-"),2L,deviation,"/")
  outcomes <- y[train,,drop=FALSE]
  intercept <- colMeans(outcomes)
  target <- sweep(outcomes,2L,intercept,"-")
  gram <- crossprod(z)+diag(penalty*sum(train),ncol(z))
  root <- chol(gram)
  coefficients <- backsolve(root,forwardsolve(t(root),crossprod(z,target)))
  predicted <- sweep(future%*%coefficients,2L,intercept,"+")
  colnames(predicted) <- colnames(y)
  predicted
}

# Each target is centered on its own global mean for Q². Retain
# the error from each test chromosome as an additive contribution.
by_chromosome <- function(values,chrom) {
  sums <- rowsum(values,chrom,reorder=FALSE)
  stopifnot(setequal(rownames(sums),prediction_chromosomes))
  sums[prediction_chromosomes,,drop=FALSE]
}
target_variation <- function(y,chrom)
  by_chromosome(sweep(y,2L,colMeans(y),"-")^2,chrom)
predict_chromosomes <- function(x,y,chrom,trace=FALSE,penalty=.03) {
  stopifnot(all(is.finite(x)),all(is.finite(y)))
  fitted <- matrix(NA_real_,nrow(y),ncol(y),dimnames=dimnames(y))
  for (chr in prediction_chromosomes) {
    test <- chrom==chr
    fitted[test,] <- ridge_prediction(x,y,!test,test,penalty)
  }
  stopifnot(all(is.finite(fitted)))
  loss <- by_chromosome((y-fitted)^2,chrom)
  if (trace) list(loss=loss,prediction=fitted) else loss
}

# Here the chromosomes are in numerical order (chr1 through chr19),
# unlike the byte order used for paired site means in 29t14.
prediction_draws <- function(seed,n=4000L) {
  np <- reticulate::import("numpy",convert=FALSE)
  rng <- np$random$default_rng(as.integer(seed))
  w <- array_from_file(rng$multinomial(19L,rep(1/19,19L),size=as.integer(n)))
  colnames(w) <- prediction_chromosomes
  stopifnot(all(rowSums(w)==19L))
  w
}

# Six image sets per cell type, nine single-channel omissions and
# joint multi-cell alternatives. Every variant includes its specified
# baseline. No predicted quantity can also appear as a feature.
image_models <- function(base) {
  models <- list(baseline=base)
  additions <- list(all=primary_channels,K27me2="H3K27me2",K27me3="H3K27me3",
           K27=c("H3K27me2","H3K27me3"),active=active_channels,repressive=repressive)
  for (cell in ensembles) for (label in names(additions))
    models[[paste(cell,label,sep="_")]] <- c(base,paste(cell,additions[[label]],sep="_"))
  for (channel in primary_channels) {
    markers <- setdiff(primary_channels,channel)
    models[[paste0("without_",channel)]] <- c(base,paste0("Granule_",markers))
  }
  models$other_cells <- c(base,unlist(lapply(ensembles[-1L],function(cell)
                                        paste(cell,primary_channels,sep="_"))))
  models$all_cells <- c(models$other_cells,paste0("Granule_",primary_channels))
  for (terms in models) stopifnot(!anyDuplicated(terms),length(intersect(terms,local_targets))==0L)
  models
}

# A comparison always subtracts the second model's Q² from the first.
# Drop-one changes conditional on the other channels are not additive.
image_comparisons <- function() {
  terms <- c("all","K27me2","K27me3","K27","active","repressive")
  contrasts <- list()
  for (cell in ensembles) {
    first <- c(paste0(cell,"_",terms),rep(paste0(cell,"_K27"),2L))
    second <- c(rep("baseline",6L),paste0(cell,c("_K27me3","_K27me2")))
    contrasts[[cell]] <- data.table(first,second)
  }
  contrasts$ablation <- data.table(first="Granule_all",second=paste0("without_",primary_channels))
  for (cell in ensembles[-1L]) {
    keep <- setdiff(terms,"K27me3")
    contrasts[[paste0("compare_",cell)]] <- data.table(first=paste0("Granule_",keep),
                                                       second=paste(cell,keep,sep="_"))
  }
  contrasts$joint <- data.table(first="all_cells",second=c("other_cells","Granule_all"))
  rbindlist(contrasts)
}

# Compare two already fitted models. The chromosome draws resample
# observed prediction errors, leaving training and feature selection fixed.
prediction_gain <- function(a,b,variation,draws,held_variation,n_by_chr) {
  difference <- b$error-a$error
  denom <- colSums(variation)
  baseline <- 1-colSums(b$error)/denom
  fitted <- 1-colSums(a$error)/denom
  gain <- colSums(difference)/denom
  stopifnot(max(abs(gain-(fitted-baseline)))<1e-9)
  samples <- (draws%*%difference)/(draws%*%variation)
  limits <- apply(samples,2L,quantile,c(.025,.975),names=FALSE,type=7)
  target <- colnames(variation)
  values <- data.table(target,baseline=baseline,q2=fitted,delta=gain,
       low=limits[1L,],high=limits[2L,],improved=colSums(difference>0),
       held_delta=(b$held-a$held)/held_variation)
  errors <- data.table(target=rep(target,each=19L),chrom=rep(prediction_chromosomes,length(target)),
      n=rep(n_by_chr,length(target)),error1=as.vector(a$error),error2=as.vector(b$error),
      sum_squares=as.vector(variation))
  list(summary=values,errors=errors)
}
