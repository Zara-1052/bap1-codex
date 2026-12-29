# 29_sides/position_shares.R
# A site can nominate both directions across the 36 K36 splits.
# Convert its two weighted signals into shares of the same locus,
# preserving the total orientation weight when counts are zero.
source("29_sides/oriented_me3.R")
source("29_coding/amount_components.R")
age_names <- c("early","adult")
side_metadata <- function(panel) {
  records <- list()
  for (age in age_names) {
    coding <- fread(file.path(study_tables,paste0("coding_",age,"_libraries.tsv")))
    side <- fread(file.path(study_tables,paste0("side_",age,"_depth.tsv")))
    stopifnot(identical(coding$key,side$key),all(coding$map30==side$map30))
    records[[age]] <- coding
  }
  stopifnot(identical(panel$ids,c(records$early$key,records$adult$key)))
  records
}
oriented_amount <- function(w,values) {
  y <- values$left*w[,1L]+values$right*w[,2L]
  z <- values$left*w[,2L]+values$right*w[,1L]
  x <- array(0,c(nrow(y),2L,ncol(y)),dimnames=list(NULL,c("high","low"),colnames(y)))
  x[,1L,] <- y
  x[,2L,] <- z
  x
}
# Adjust for collection and sex whenever the term is estimable.
# Genotype is balanced in every stratum and its coefficient equals
# the difference in group means. A whole-chromosome resample
# conditions on these same animal profiles.
fraction_fit <- function(share,w,meta,draw,chrom) {
  v <- colSums(w*share)
  x <- library_design(meta)
  fit <- lm.fit(x,v)
  n <- length(v)%/%2L
  a <- v[seq_len(n)]
  b <- v[n+seq_len(n)]
  effect <- mean(b-a)
  stopifnot(abs(tail(fit$coefficients,1L)-effect)<1e-8)
  variance <- solve(crossprod(x))[ncol(x),ncol(x)]*sum(fit$residuals^2)/fit$df.residual
  stopifnot(variance>0)
  margin <- qt(.975,fit$df.residual)*sqrt(variance)
  independent <- welch_limits(list(a,b),c(-1,1))
  y <- chromosome_totals(w*share,chrom,draw)/as.vector(chromosome_totals(w,chrom,draw))
  change <- group_change(y)
  limits <- probability_limits(change)
  row <- data.table(estimate=effect,variance=variance,df=as.numeric(fit$df.residual),
          low=effect-margin,high=effect+margin,first=mean(a),second=mean(b),
          unpaired_low=independent[1L],unpaired_high=independent[2L],chr_low=limits[1L],chr_high=limits[2L])
  list(row=row,genome=change,samples=v,groups=list(a,b),design=x)
}

# Zero total signal gets an even split except in the complete-count
# sensitivity, which excludes the locus from both ages. To apply a
# prior on the count scale multiply its size by the original locus mass.
fixed_shares <- function(q,arms,meta) {
  total <- lapply(arms,function(x)x[,1L,]+x[,2L,])
  observed <- rowSums(do.call(cbind,total)<=0)==0L
  results <- list()
  for (method in c("half","observed","add_half","add_two")) {
    use <- if (method=="observed") observed else rep(TRUE,nrow(q))
    n <- sum(use)
    chr <- q$chrom[use]
    if (n<50L || uniqueN(chr)<5L) {
      results[[method]] <- data.table(method=method,n=n,age="unsupported")
      next
    }
    raw_mass <- q$mass[use]
    w <- raw_mass/sum(raw_mass)
    draw <- chromosome_draws(chr)
    prior <- switch(method,add_half=.5,add_two=2,0)
    comparison <- list()
    for (age in age_names) {
      high <- arms[[age]][use,1L,]
      adjustment <- prior*raw_mass
      denominator <- total[[age]][use,]+2*adjustment
      share <- (high+adjustment)/denominator
      share[denominator==0] <- .5
      stopifnot(all(share>=0 & share<=1))
      comparison[[age]] <- fraction_fit(100*share,w,meta[[age]],draw,chr)
      results[[paste(method,age)]] <- cbind(method=method,n=n,age=age,comparison[[age]]$row)
    }
    delta <- age_difference(comparison$early,comparison$adult)
    results[[paste(method,"delta")]] <- cbind(method=method,n=n,age="adult_minus_early",delta)
  }
  rbindlist(results,fill=TRUE)
}
