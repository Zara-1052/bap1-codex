# 56_pilot/neighbor_effects.R
# Fit 18 seven-column models on the very same positions. Collect
# chromosome sums once, then take two flanking columns at a time.
source("56_pilot/pair_estimates.R")
neighbor_design <- function(panel,codes) {
  profiles <- orientation_scores(0:4095)
  base <- cbind(intercept=1,profiles[panel$code+1L,c("A","B","TM","D1")])
  flanks <- lapply(colnames(codes),function(offset) {
    word <- codes[,offset]
    shift <- profiles[ifelse(word>=0L,word+1L,NA_integer_),c("A","TM")]
    colnames(shift) <- paste0(colnames(shift),offset)
    shift
  })
  cbind(base,do.call(cbind,flanks))
}
fit_neighbors <- function(x,y,chrom,offsets) {
  blocks <- chromosome_products(x,y,chrom)
  full <- Reduce("+",blocks)
  parts <- c(list(full),lapply(blocks,function(piece) full-piece))
  estimates <- array(NA_real_,c(20,length(offsets),7,ncol(y)),
           dimnames=list(c("full",autosomes),offsets,shared_features,colnames(y)))
  for (j in seq_along(offsets)) {
    terms <- c(shared_features[1:5],paste0(c("A","TM"),offsets[j]))
    for (k in 1:20) estimates[k,j,,] <- solve_moments(parts[[k]],terms,colnames(y))
    if (offsets[j]==21) {
      direct <- lm.fit(x[,terms],y)$coefficients
      stopifnot(max(abs(estimates[1,j,,]-direct))<1e-7)
    }
  }
  estimates
}

# The two members of a pilot pair may have very different coverage.
# A difference of the separately fitted slopes uses more dyads with
# two observed strands. The shared calculations use either common side.
neighbor_pilot <- function(pilot,panel,pair) {
  p <- pilot_pair(pilot,pair,other_adults(panel,pair))
  list(control=list(keep=rowSums(p$depth[,1,]>0)==2L,
                    values=cbind(control=p$rates[,1,1]-p$rates[,1,2])),
       mutant=list(keep=rowSums(p$depth[,2,]>0)==2L,
                   values=cbind(mutant=p$rates[,2,1]-p$rates[,2,2])),
       common=list(keep=p$mask$same_observed,
                   values=cbind(common_adjusted=p$adjusted,common_raw=p$naive)))
}

# First average across assignments for the same omission. The center
# slope itself can move slightly because each model has a different
# pair of adjustment terms. Preserve both the spread and its mean.
summarize_neighbors <- function(sets,offsets) {
  average <- Reduce("+",sets)/length(sets)
  details <- data.frame(offset=offsets)
  for (term in shared_features) {
    estimate <- average[,,term]
    bounds <- genomic_interval(estimate)[,-1]
    full <- do.call(rbind,lapply(sets,function(z) z[1,,term]))
    bounds$split_low <- apply(full,2,min)
    bounds$split_high <- apply(full,2,max)
    names(bounds) <- c(term,paste0(term,"_",names(bounds)[-1]))
    details <- cbind(details,bounds)
  }
  center <- rowMeans(average[,,"A"])
  control <- average[,,"shift_A"]
  difference <- matrix(center-rowMeans(control),ncol=1,dimnames=list(NULL,"contrast"))
  interval <- genomic_interval(difference)
  a <- details$A
  shifted <- details$shift_A
  comparison <- data.frame(center=unname(center[1]),center_min=min(a),center_max=max(a),
      control_min=min(shifted),control_max=max(shifted),control_mean=mean(shifted),
      control_median=median(shifted),n_controls=length(shifted),n_more_negative=sum(shifted<=center[1]),
      n_as_large=sum(abs(shifted)>=abs(center[1])),center_vs_control_mean=interval$value,
      lo=interval$lo,hi=interval$hi)
  list(average=average,details=details,comparison=comparison)
}
