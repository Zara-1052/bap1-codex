# 68_orientation/inner_sequence.R
# Compare strand slopes conditional on all central letters, optionally
# holding each ordered outer pair fixed. No grouping spans chromosomes
# until the held-out assembly is selected and the weights are recomputed.
source("68_orientation/match_words.R")
nested_outcomes <- c("T","M","H","fail","nocall","different","deletion","depth")
nested_arms <- c("gain","loss","gain_minus_loss")

# A 6-base TET or DNMT1 score cannot vary within an exact 6-mer.
# Keep A and B there. The 4-mer model permits all four coefficients.
flank_models <- function(profile) {
  w <- profile$words
  bases <- sequence_matrix(profile,0:4095,"strand")[,orientation_terms]
  four <- as.integer(factor(substr(w,3,6)))
  six <- as.integer(factor(substr(w,2,7)))
  outer_pair <- function(i) {
    pair <- factor(paste0(substr(w,i,i),substr(w,9-i,9-i)))
    stopifnot(nlevels(pair)==16,levels(pair)[1]=="AA")
    x <- model.matrix(~pair)[,-1]
    colnames(x) <- paste0("pair",i,"_",levels(pair)[-1])
    x
  }
  list(unadjusted_flanks=list(terms=orientation_terms,x=bases,inner=NULL),
       fixed4=list(terms=orientation_terms,x=bases,inner=four),
       fixed4_outer=list(terms=orientation_terms,x=cbind(bases,outer_pair(1),outer_pair(2)),inner=four),
       fixed6=list(terms=c("A","B"),x=bases[,1:2],inner=six),
       fixed6_outer=list(terms=c("A","B"),x=cbind(bases[,1:2],outer_pair(1)),inner=six))
}

# Recover equal-arm averages of the strand gaps by word. Each
# background contributes the smaller count before summing over T/H
# bins. A word with zero weight contributes no information.
nested_targets <- function(cells,y,omit) {
  totals <- cells$total
  if (omit>0L) {
    idx <- which(cells$chrom==omit)
    rows <- cells$sites[idx]
    totals <- totals-grouped_totals(cells$group[idx],cbind(n=1,y[rows,,drop=FALSE]),nrow(totals))
  }
  tally <- matrix(totals[,"n"],ncol=2,byrow=TRUE)
  share <- pmin(tally[,1],tally[,2])
  mass <- grouped_totals(cells$words,cbind(w=share),4096L)[,1]
  digest_arm <- function(arm) {
    z <- totals[seq(arm,nrow(totals),2),,drop=FALSE]
    means <- z[,-1]/replace(z[,1],z[,1]==0,1)
    grouped_totals(cells$words,share*means,4096L)/replace(mass,mass==0,1)
  }
  gain <- digest_arm(1L)
  loss <- digest_arm(2L)
  list(weight=mass,y=cbind(gain,loss,gain-loss))
}

# Remove the weighted mean within each short word from all
# predictors. The reciprocal inverse diagonal measures the remaining
# information on a particular coefficient after adjusting the others.
nested_slopes <- function(weight,y,models) {
  out <- list()
  for (label in names(models)) {
    spec <- models[[label]]
    z <- spec$x
    id <- spec$inner
    if (!is.null(id)) {
      n <- as.vector(rowsum(weight,id,reorder=TRUE))
      means <- rowsum(weight*z,id,reorder=TRUE)/replace(n,n==0L,1)
      z <- z-means[id,,drop=FALSE]
    }
    gram <- crossprod(z*weight,z)
    condition <- kappa(gram,exact=TRUE)
    if (condition>=1e5) stop("Ill-conditioned design ",label," at ",condition)
    slopes <- solve(gram,crossprod(z*weight,y))
    stopifnot(max(abs(slopes[,1:8]-slopes[,9:16]-slopes[,17:24]))<1e-8)
    information <- 1/diag(solve(gram))
    if (label=="unadjusted_flanks") full <- information
    for (variable in spec$terms) {
      values <- matrix(slopes[variable,],nrow=3L,byrow=TRUE,dimnames=list(NULL,nested_outcomes))
      out[[length(out)+1L]] <- data.frame(model=label,variable,arm=nested_arms,condition,
         retained=unname(information[variable]/full[variable]),values)
    }
  }
  dplyr::bind_rows(out)
}
