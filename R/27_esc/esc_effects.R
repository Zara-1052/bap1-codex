# 27_esc/esc_effects.R
# Keep site assignments and uncensored ChIP counts separate. The
# chromosome omission holds membership fixed and redistributes each
# arm's weights over the chromosomes that remain.

# Each column is a library. The first row is the full weighted mean,
# the remaining rows are the corresponding leave-one-chromosome means.
group_means <- function(y,w,chrom,levels=sort(unique(chrom),method="radix")) {
  stopifnot(nrow(y)==length(w),length(chrom)==length(w),abs(sum(w)-1)<1e-8)
  observed <- as.vector(crossprod(w,y))
  removed <- rowsum(y*w,chrom,reorder=FALSE)
  mass <- rowsum(matrix(w,ncol=1L),chrom,reorder=FALSE)
  if (max(mass)>=1-1e-9) balance_failure("A chromosome contains an entire group")
  i <- match(levels,rownames(mass))
  held <- matrix(observed,nrow=length(levels),ncol=ncol(y),byrow=TRUE)
  keep <- !is.na(i)
  held[keep,] <- (held[keep,,drop=FALSE]-removed[i[keep],,drop=FALSE])/(1-mass[i[keep],1L])
  all <- rbind(observed,held)
  dimnames(all) <- list(c("all",levels),colnames(y))
  all
}

# Subtract first condition from second on the same windows. In a paired
# experiment with multiple replicate numbers, report each individual
# difference and the equally weighted mean. Only supplied, complete
# profiles enter the more complex preplanned comparisons.
panel_changes <- function(panel,y,marks=c("tri","ub","di","ac","input")) {
  output <- list()
  for (mark in marks) {
    contrasts <- list()
    for (name in panel$contrasts$contrast) {
      pair <- paired_rows(panel,name,mark)
      if (is.null(pair)) next
      d <- y[,pair$second,drop=FALSE]-y[,pair$first,drop=FALSE]
      if (ncol(d)>1L) {
        for (j in seq_len(ncol(d))) contrasts[[paste0(name,"_",j)]] <- d[,j]
      }
      contrasts[[name]] <- rowMeans(d)
    }
    if (!length(contrasts)) next
    if (all(c("clone1","clone2") %in% names(contrasts)))
      contrasts$E14 <- (contrasts$clone1+contrasts$clone2)/2
    add_difference <- function(name,first,second) {
      if (all(c(first,second) %in% names(contrasts)))
        contrasts[[name]] <<- contrasts[[first]]-contrasts[[second]]
    }
    add_difference("AJ_minus_E14","AJ","E14")
    add_difference("AJ_minus_EV","AJ","EV")
    add_difference("PCL_minus_TCF","PCL","TCF")
    add_difference("AJ_vs_PCL","AJ_minus_E14","PCL_minus_TCF")
    add_difference("rescue_minus_EV","rescue","EV")
    output[[mark]] <- do.call(cbind,contrasts)
  }
  output
}

# Summarize the response of the upper relative to the lower sites under
# three scales. Restrict both groups to the same eligible population.
compare_arms <- function(panel,weights,eligible,definition,population="all") {
  selected <- eligible & rowSums(weights)>0
  w <- weights[selected,,drop=FALSE]
  total <- colSums(w)
  if (min(total)<=0) balance_failure("zero assignment support")
  w <- sweep(w,2L,total,"/")
  chrom <- panel$sites$chrom[selected]
  names <- sort(unique(chrom),method="radix")
  if (length(names)<5L || min(colSums(w>0))<10L) balance_failure("fewer than 5 chromosomes or 10 sites in an arm")
  if (max(rowsum(w,chrom))>.85) balance_failure("one chromosome has >85 percent of weight")
  arms <- data.table(n_site=nrow(w),n_chr=length(names),n_upper=sum(w[,1L]>0),n_lower=sum(w[,2L]>0),
        ess_upper=1/sum(w[,1L]^2),ess_lower=1/sum(w[,2L]^2),mass_upper=total[1L],mass_lower=total[2L])
  raw <- panel$counts[selected,,drop=FALSE]
  signals <- list(ratio=raw,meanlog=panel$log[selected,,drop=FALSE],
                  rx_difference=sweep(raw,2L,panel$meta$rx_factor,"*"))
  measures <- samples <- omitted <- list()
  key <- cbind(definition,population)
  for (mode in names(signals)) {
    high <- group_means(signals[[mode]],w[,1L],chrom)
    low <- group_means(signals[[mode]],w[,2L],chrom)
    if (mode=="ratio") {
      if (min(high,low)<=0) balance_failure("zero weighted mean after omission")
      between <- log2(high/low)
    } else between <- high-low
    samples[[mode]] <- cbind(key,summary=mode,panel$meta[,.(gsm,mark,cell,rep)],
                            high=high[1L,],low=low[1L,],contrast=between[1L,])
    outcomes <- panel_changes(panel,between)
    for (mark in names(outcomes)) {
      y <- outcomes[[mark]]
      for (comparison in colnames(y)) {
        estimate <- y[1L,comparison]
        deleted <- y[-1L,comparison]
        limits <- omission_bounds(estimate,deleted)
        label <- paste(mode,mark,comparison)
        measures[[label]] <- cbind(key,arms,data.table(mark,summary=mode,contrast=comparison,estimate,
                          chr_low=limits[1L],chr_high=limits[2L],min_delete=min(deleted),max_delete=max(deleted)))
        omitted[[label]] <- cbind(key,data.table(mark,summary=mode,contrast=comparison,
                                     chromosome=names(deleted),estimate=as.numeric(deleted)))
      }
    }
  }
  list(effects=rbindlist(measures),samples=rbindlist(samples),omissions=rbindlist(omitted))
}
