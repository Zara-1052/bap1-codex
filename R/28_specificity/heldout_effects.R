# 28_specificity/heldout_effects.R
# Select on two dates and measure on the complementary pair. These six
# comparisons reuse the same four dates. The resulting range describes
# sensitivity, not a confidence interval across independent collections.
date_pairs <- combn(1:4,2L,simplify=FALSE)
date_label <- function(dates,ids) paste(dates$date[ids],collapse="+")

# Linear interpolation from the nearer order statistic reproduces the
# original quantile convention, including exact threshold ties.
quantile_points <- function(values,probabilities) {
  ordered <- sort.int(values,method="radix")
  position <- (length(ordered)-1L)*probabilities
  left <- floor(position)+1L
  right <- pmin(length(ordered),left+1L)
  h <- position-floor(position)
  delta <- ordered[right]-ordered[left]
  ifelse(h<.5,ordered[left]+h*delta,ordered[right]-(1-h)*delta)
}
match_depth <- function(peaks,reference) {
  limits <- quantile_points(peaks,seq(0,1,length.out=11L))
  limits[c(1L,11L)] <- c(-Inf,Inf)
  group <- findInterval(peaks,limits)
  comp <- findInterval(reference,limits)
  p <- tabulate(group,nbins=10L)/length(peaks)
  q <- tabulate(comp,nbins=10L)/max(1L,length(reference))
  # Weights are per comparison observation. Never impute a member
  # to an empty reference cell even if the target has support there.
  w <- p[comp]/q[comp]
  list(weights=w,peaks=group,null=comp,limits=limits,p=p,q=q)
}
running_mass <- function(w) {
  if (all(w==1)) return(as.numeric(seq_along(w)))
  # The original threshold was the first cumulative mass at the target.
  # Use the same sequential double scan, not a long-double running sum.
  as.numeric(reticulate::py_to_r(np$cumsum(as.numeric(w),dtype="float64")))
}
weighted_thresholds <- function(x,w,probs) {
  o <- order(x,method="radix")
  cumulative <- running_mass(w[o])
  cut <- probs*cumulative[length(cumulative)]
  index <- findInterval(cut,cumulative,left.open=TRUE)+1L
  x[o[pmin(index,length(x))]]
}
region_scores <- function(table,dates,ref) {
  a <- date_matrices(table,dates)
  o <- offset_matrix(table,dates,ref)
  if (anyNA(o)) stop("Missing offset entered ",ref)
  m <- a$mut
  c <- a$ctrl
  variance <- (1/log(2)^2)*(1/(m+1)+1/(c+1))
  list(mut=m,ctrl=c,offset=o,excess=region_change(m,c,dates)-o,
       variance=variance,abundance=table$T,
       expected=sweep(c,2L,dates$N_mut/dates$N_ctrl,"*")*power_two(o))
}
two_date_mean <- function(x,ids) (x[,ids[1L]]+x[,ids[2L]])/2
selection_stat <- function(measure,which,rank) {
  score <- two_date_mean(measure$excess,which)
  if (rank=="z") score <- score/(.5*sqrt(measure$variance[,which[1L]]+measure$variance[,which[2L]]))
  score
}

# The later study computes a set change by summing expected mutant
# molecules over the selected peaks. The earlier study uses one global
# quiet shift and subtracts it from the log of the pooled share ratio.
set_change <- function(measure,w,selected,dates,global=FALSE) {
  count <- colSums(measure$mut[selected,,drop=FALSE]*w[selected])
  if (global) {
    control <- colSums(measure$ctrl[selected,,drop=FALSE]*w[selected])
    change <- log2((count/dates$N_mut)/(control/dates$N_ctrl))-measure$offset[1L,]
    change[control<=0] <- NA_real_
  } else {
    expected <- colSums(measure$expected[selected,,drop=FALSE]*w[selected])
    change <- log2(count/expected)
    change[expected<=0] <- NA_real_
  }
  change[count<=0] <- NA_real_
  change
}

# For each weighted tail, admit *every* tie at the cutoff. Keep group
# membership separate from readout and retain a packed bit per position.
holdout <- function(measure,w,dates,rank="raw",tails=c(.05,.1,.2),global=FALSE,
                    member=NULL,keep_sites=FALSE,splits=date_pairs) {
  rows <- selections <- list()
  total <- colSums(measure$ctrl*w)
  for (select in splits) {
    held <- setdiff(1:4,select)
    statistic <- selection_stat(measure,select,rank)
    average <- two_date_mean(measure$excess,held)
    limits <- weighted_thresholds(statistic,w,c(tails,1-tails))
    for (k in seq_along(limits)) {
      loss <- k<=length(tails)
      fraction <- tails[(k-1L)%%length(tails)+1L]
      threshold <- limits[k]
      chosen <- if (loss) statistic<=threshold else statistic>=threshold
      group_weight <- sum(w[chosen])
      change <- set_change(measure,w,chosen,dates,global)
      ctrl <- colSums(measure$ctrl[chosen,,drop=FALSE]*w[chosen])
      middle <- weighted_thresholds(average[chosen],w[chosen],.5)
      result <- data.table(rank=rank,sel=date_label(dates,select),held=date_label(dates,held),
            tail=fraction,direction=if(loss)"loss" else "gain",n_selected=sum(chosen),
            frac_selected=group_weight/sum(w),ctrl_frag_share_held=sum(ctrl[held])/sum(total[held]),
            insample_set_excess=mean(change[select]),held_date1=dates$date[held[1L]],held_date2=dates$date[held[2L]],
            held_excess_date1=change[held[1L]],held_excess_date2=change[held[2L]],
            held_set_excess=mean(change[held]),held_median_excess=middle)
      if (global) {
        result[,c("w_selected","ctrl_frag_share_all"):=list(group_weight,sum(ctrl)/sum(total))]
        setnames(result,"held_median_excess","held_median_peak_excess")
      }
      if (!is.null(member)) {
        result[,n_in_set:=sum(chosen & member)]
        result[,precision_vs_set:=n_in_set/sum(chosen)]
        result[,recall_of_set:=n_in_set/sum(member)]
      }
      result[,c("cutoff","ties"):=list(threshold,sum(statistic==threshold))]
      rows[[length(rows)+1L]] <- result
      if (keep_sites) selections[[length(selections)+1L]] <- packBits(as.raw(c(chosen,rep(FALSE,(-length(chosen))%%8L))))
    }
  }
  list(rows=rbindlist(rows),members=selections)
}

# The three unordered partitions assess agreement before selecting
# any tail. Use population covariance with normalized observation weights.
date_covariance <- function(measure,w,dates) {
  fraction <- w/sum(w)
  rbindlist(lapply(2:4,function(second) {
    first <- c(1L,second)
    other <- setdiff(1:4,first)
    a <- two_date_mean(measure$excess,first)
    b <- two_date_mean(measure$excess,other)
    ma <- sum(fraction*a)
    mb <- sum(fraction*b)
    cov <- sum(fraction*(a-ma)*(b-mb))
    va <- sum(fraction*(a-ma)^2)
    vb <- sum(fraction*(b-mb)^2)
    data.table(pairA=date_label(dates,first),pairB=date_label(dates,other),cov,var_A=va,var_B=vb,
               corr=cov/sqrt(va*vb),mean_A=ma,mean_B=mb)
  }))
}
