# 29_marker/marker_rates.R
# A region is the unit for both the frequency and the mean covered
# fraction. Unweighted event counts describe the actual arm membership.
source("29_marker/marker_balance.R")
source("29_polycomb/regional_effects.R")

# A chromosome with ten events contributes ten, with that draw's
# multiplicity. Recompute the total weight in each arm for every draw.
# Empty event denominators remain explicit in the interval table.
event_rates <- function(events,group,w,chrom,draws) {
  y <- as.matrix(events)
  storage.mode(y) <- "double"
  stopifnot(all(y %in% c(0,1)),all(abs(colSums(w)-1)<1e-10))
  members <- colSums(y[group,,drop=FALSE])
  comparison <- colSums(y[!group,,drop=FALSE])
  totals <- crossprod(w,y)
  eligible <- chromosome_totals(w,chrom,draws)
  stopifnot(min(eligible)>0L)
  a <- chromosome_totals(y*w[,1L],chrom,draws)/eligible[,1L]
  b <- chromosome_totals(y*w[,2L],chrom,draws)/eligible[,2L]
  differences <- apply(a-b,2L,probability_limits)
  ratio <- ifelse(totals[2L,]>0,totals[1L,]/totals[2L,],NA_real_)
  ratios <- matrix(NA_real_,2L,ncol(y))
  zeros <- colSums(b==0)
  defined <- which(!is.na(ratio) & zeros==0 & members>0 & comparison>0)
  for (j in defined) ratios[,j] <- probability_limits(a[,j]/b[,j])
  data.table(measure=colnames(y),events_first=members,events_other=comparison,
    rate_first=totals[1L,],rate_other=totals[2L,],difference=totals[1L,]-totals[2L,],
    chr_low=differences[1L,],chr_high=differences[2L,],ratio,
    ratio_low=ratios[1L,],ratio_high=ratios[2L,],zero_control_draws=zeros)
}

# The medians describe unweighted members. Only the means and mean
# differences use the fitted overlap weights.
mean_levels <- function(values,group,w,chrom,draws) {
  y <- as.matrix(values)
  average <- crossprod(w,y)
  effect <- population_contrast(y,w[,1L],w[,2L],chrom,draws)
  limits <- apply(effect$boot,2L,probability_limits)
  data.table(field=colnames(y),first_mean=average[1L,],other_mean=average[2L,],diff=effect$value,
    chr_low=limits[1L,],chr_high=limits[2L,],median_first=apply(y[group,,drop=FALSE],2L,median),
    median_other=apply(y[!group,,drop=FALSE],2L,median))
}

# Each combination of contrast, population and match has its own
# eligible rows. Pass each result back separately to retain every key.
marker_summary <- function(d,weights,support,draws) {
  yes_no <- grep("(_any|_none|_all|_all_below_10pct|_below25|_above75|_undetected)$",names(d),value=TRUE)
  continuous <- setdiff(grep("(_fraction|_density|_rank)$",names(d),value=TRUE),"dpa_rank")
  rates <- means <- list()
  for (j in seq_len(nrow(support))) {
    info <- support[j,..whole_keys]
    selected <- comparison_rows(d,weights,info)
    x <- selected$x
    calls <- event_rates(x[,..yes_no],selected$case,selected$w,x$chrom,draws)
    levels <- mean_levels(x[,..continuous],selected$case,selected$w,x$chrom,draws)
    rates[[j]] <- cbind(info,calls)
    means[[j]] <- cbind(info,levels)
  }
  examples <- d[M25_gene %in% c("Reck","Plxnb1","Elovl2","Syt1")]
  list(rates=rbindlist(rates),means=rbindlist(means),examples=examples)
}
