# 77_matched_histories/lab_contrasts.R
# Joint weighting makes the same P7 spectrum contribute to both
# studies. The normalizations must be constant across lab pools.
source("77_matched_histories/shared_weights.R")

# The four adult pool pairs are female batches 1 and 2 followed
# by male batches 1 and 2. The four columns per pool are late core,
# other core, late flank, other flank in that order.
pool_differences <- function(values) {
  stopifnot(ncol(values)==64L)
  pair <- function(index) {
    wt <- index*4L+1:4
    values[,wt+16L]-values[,wt]
  }
  matched <- lapply(8:11,pair)
  observed <- do.call(rbind,lapply(matched,function(x) x[1, ]))
  list(change=Reduce(`+`,matched)/4,paired=spatial_difference(observed)[,"difference"])
}

# First and second are spatial effects from the two histories,
# or their contrasts when directly comparing two definitions.
# Genomic intervals treat all libraries as fixed. Only a laboratory
# comparison has a separate t interval from the four pool strata.
report_history <- function(meta,first,second,pairs=NULL) {
  difference <- first-second
  ci <- quantile(difference[-1],c(.025,.975),names=FALSE,type=7L)
  entry <- data.frame(meta,spatial_late=first[1],spatial_other=second[1],
          difference=difference[1],lo=ci[1],hi=ci[2],row.names=NULL)
  if (!is.null(pairs)) {
    stopifnot(length(pairs)==4L,abs(mean(pairs)-difference[1])<1e-10)
    half <- qt(.975,df=3L)*sd(pairs)/2
    entry <- data.frame(entry,as.list(setNames(pairs,paste0("pair",0:3))),
                        pool_lo=mean(pairs)-half,pool_hi=mean(pairs)+half)
  }
  list(summary=entry,draws=difference,pairs=pairs)
}

# Select the common mass from the six PC channels. Share that
# total over the contributing half- or whole-dyad measurements of
# each laboratory history and window. The effective dyad count is
# approximate because strands from one dyad can fall in distinct bins.
paired_rates <- function(assays,sites,groups,draws) {
  windows <- c("core","flank")
  pc <- channel_grid(assays,groups,windows)
  n <- measurement_grid(sites,groups,windows,"n")
  fit <- common_weights(pc$n,n)
  stopifnot(!is.null(fit))
  pc_den <- resample_sums(pc$n,fit$active,fit$pc,draws)
  lab_den <- resample_sums(n,fit$active,fit$lab,draws)
  stopifnot(min(pc_den)>0,min(lab_den)>0)
  rate <- 100*resample_sums(pc$C,fit$active,fit$pc,draws)/pc_den
  lab <- list()
  for (mark in c("m","h")) {
    counts <- measurement_grid(sites,groups,windows,paste0("lib",0:15,"_",mark))
    numerator <- resample_sums(counts,fit$active,fit$lab,draws)
    lab[[mark]] <- numerator/lab_den[,rep(1:4,16L)]
  }
  lab$s <- lab$m+lab$h
  list(pc=rate,lab=lab,fit=fit)
}
# Compute a full set of comparisons within one read and quality
# choice. Keep all resamples, so direct history comparisons can use
# the actual paired differences, without subtracting two intervals.
joint_responses <- function(measurements,sites,mode,quality,draws,histories=paired_histories()) {
  records <- supported <- weights <- list()
  for (i in seq_len(nrow(histories))) {
    groups <- c(histories$late[i],histories$other[i])
    pair <- paste(groups,collapse=" ")
    inputs <- paired_rates(measurements,sites,groups,draws)
    d <- inputs$fit
    label <- list(mode=mode,quality=quality,late=groups[1],other=groups[2])
    meta <- c(label,list(strata=sum(d$active)))
    supported[[pair]] <- data.frame(meta,
              expand.grid(group=groups,window=c("core","flank"),stringsAsFactors=FALSE),
              eligible=d$lab_n,used=d$lab_used,effective_dyads_approx=d$approximate)
    weights[[pair]] <- data.frame(label,weight_table(d,groups,c("core","flank")))
    for (control in c("WT1","WT2","mean")) {
      source <- paste0("pc_vs_",control)
      delta <- history_change(inputs$pc,control)
      for (mark in names(delta)) {
        y <- spatial_difference(delta[[mark]])
        identity <- c(meta,list(source=source,mark=mark))
        records[[paste(pair,source,mark)]] <- report_history(identity,y[,1],y[,2])
      }
    }
    for (mark in names(inputs$lab)) {
      outcome <- pool_differences(inputs$lab[[mark]])
      y <- spatial_difference(outcome$change)
      identity <- c(meta,list(source="lab",mark=mark))
      records[[paste(pair,"lab",mark)]] <- report_history(identity,y[,1],y[,2],outcome$paired)
    }
  }
  list(records=records,support=dplyr::bind_rows(supported),weights=dplyr::bind_rows(weights))
}

# The extension compares the entire spatial history difference in
# PC ATAC against the same statistic in Frank and granule H3K27ac.
contrast_definitions <- function(records) {
  out <- list()
  comparison <- c(frank_late="frank_early",gc_late="gc_early")
  for (late in names(comparison)) for (source in c("pc_vs_mean","pc_vs_WT1","pc_vs_WT2","lab")) {
    for (mark in c("m","s","h")) {
      first <- records[[paste("pc_late pc_early",source,mark)]]
      other <- records[[paste(late,comparison[[late]],source,mark)]]
      meta <- as.list(first$summary[1,c("mode","quality","late","other","strata","source","mark")])
      meta$late <- "pc_split"
      meta$other <- paste0(late,"_split")
      meta$strata <- NA_integer_
      p <- if (source=="lab") first$pairs-other$pairs else NULL
      out[[paste(late,source,mark)]] <- report_history(meta,first$draws,other$draws,p)$summary
    }
  }
  dplyr::bind_rows(out)
}
