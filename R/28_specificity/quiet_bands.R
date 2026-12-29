# 28_specificity/quiet_bands.R
# Estimate how often a peak exceeds the same control-defined threshold
# on two independent date pairs. A peak contributes to the denominator
# even when its comparison stratum is too small to classify it.

replicated_calls <- function(p,n,w,dates,global=FALSE) {
  groups <- match_depth(p$abundance,n$abundance)
  control <- rowSums(p$ctrl)
  control_null <- rowSums(n$ctrl)
  summaries <- cutoffs <- flags <- list()
  for (select in date_pairs) {
    held <- setdiff(1:4,select)
    low <- high <- rep(FALSE,length(control))
    low_ref <- high_ref <- rep(FALSE,length(control_null))
    a <- two_date_mean(p$excess,select)
    b <- two_date_mean(p$excess,held)
    first <- two_date_mean(n$excess,select)
    second <- two_date_mean(n$excess,held)
    sel <- date_label(dates,select)
    check <- date_label(dates,held)
    excluded <- 0L
    for (k in sort(unique(groups$peaks))) {
      index <- which(groups$peaks==k)
      ref <- which(groups$null==k)
      possible <- length(ref)>=50L
      t <- if (possible) quantile_points(first[ref],c(.05,.95)) else c(NA_real_,NA_real_)
      h <- if (possible) quantile_points(second[ref],c(.05,.95)) else c(NA_real_,NA_real_)
      cutoffs[[paste(sel,k)]] <- data.table(sel,held=check,decile=k-1L,n_peaks=length(index),
           n_windows=length(ref),eligible=possible,low_select=t[1L],high_select=t[2L],
           low_held=h[1L],high_held=h[2L])
      if (!possible) {
        excluded <- excluded+length(index)
        next
      }
      # Unlike the inclusive tails these tests are strict in both halves.
      low[index] <- a[index]<t[1L] & b[index]<h[1L]
      high[index] <- a[index]>t[2L] & b[index]>h[2L]
      low_ref[ref] <- first[ref]<t[1L] & second[ref]<h[1L]
      high_ref[ref] <- first[ref]>t[2L] & second[ref]>h[2L]
    }
    for (direction in c("loss","gain")) {
      case <- if(direction=="loss") low else high
      other <- if(direction=="loss") low_ref else high_ref
      id <- paste(sel,direction)
      value <- if(any(case)) mean(set_change(p,rep(1,length(case)),case,dates,global)[held]) else NA_real_
      row <- data.table(sel,held=check,direction,n_peaks=length(case),n_peaks_unclassifiable=excluded,
           n_called=sum(case),frac_peaks=mean(case),null_frac=sum(w[other])/sum(w),
           ctrl_frag_frac=sum(control[case])/sum(control),
           null_ctrl_frag_frac=sum((control_null*w)[other])/sum(control_null*w),held_set_excess_called=value)
      row[,net_frac_peaks:=frac_peaks-null_frac]
      row[,net_ctrl_frag_frac:=ctrl_frag_frac-null_ctrl_frag_frac]
      if(global) {
        row[,n_peaks_unclassifiable:=NULL]
        setnames(row,"null_frac","null_frac_windows")
      }
      summaries[[id]] <- row
      flags[[id]] <- list(peaks=which(case),reference=which(other))
    }
  }
  list(rows=rbindlist(summaries),cutoffs=rbindlist(cutoffs),positions=flags)
}

# Define the density boundaries on control counts of the *selection*
# dates only. A minimum of twenty observations applies to each region
# set in each density class. Keep the unmatched groups visible.
density_comparison <- function(groups,dates,reference,name="readable_bp") {
  values <- lapply(groups,function(d)region_scores(d,dates,reference))
  rows <- assignments <- list()
  for (select in date_pairs) {
    held <- setdiff(1:4,select)
    density <- lapply(names(groups),function(set) {
      control <- values[[set]]$ctrl
      width <- groups[[set]][[if(set=="peaks")"readable_bp" else name]]
      rowSums(control[,select,drop=FALSE])/sum(dates$N_ctrl[select])/(width/1000)
    })
    names(density) <- names(groups)
    edges <- quantile_points(density$peaks,seq(0,1,length.out=11L))
    edges[c(1L,11L)] <- c(-Inf,Inf)
    control_total <- sum(values$peaks$ctrl[,held,drop=FALSE])
    sel <- date_label(dates,select)
    for (group in names(groups)) {
      z <- values[[group]]
      index <- findInterval(density[[group]],edges)
      assignments[[paste(sel,group)]] <- as.raw(index)
      w <- rep(1,length(index))
      for (k in 1:10) {
        inside <- index==k
        n <- sum(inside)
        row <- data.table(set=group,decile=k-1L,sel,n)
        if(n>=20L) {
          effect <- set_change(z,w,inside,dates)
          row[,c("dens_lo","dens_hi","held_set_excess","insample_set_excess",
                  "ctrl_frag_share_held"):=list(edges[k],edges[k+1L],mean(effect[held]),
                    mean(effect[select]),if(group=="peaks") sum(z$ctrl[inside,held])/control_total else NA_real_)]
        }
        rows[[paste(sel,group,k)]] <- row
      }
    }
  }
  list(rows=rbindlist(rows,use.names=TRUE,fill=TRUE),assignments=assignments)
}
