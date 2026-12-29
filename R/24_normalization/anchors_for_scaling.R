# 24_normalization/anchors_for_scaling.R
# Compute the reference quantities that define each normalization.
# All matrices have regions in rows and independent libraries in columns.
source("24_normalization/bin_matrices.R")

# Geometric mean per region and median log ratio per library. Regions
# with a zero in any library do not supply a common reference value.
ratio_scale <- function(x) {
  used <- rowSums(x>0)==ncol(x)
  transformed <- log(x[used,,drop=FALSE])
  center <- rowMeans(transformed)
  factors <- exp(matrixStats::colMedians(transformed-center))
  list(factors=factors,used=used)
}

# The denominator for the sample is all of its readable midpoints.
# The denominator for the proposed shape is its mass on the *retained*
# windows, after dropping values at or below the fifth percentile.
background_bound <- function(counts,shape,rf,q) {
  supported <- rf>=.5
  floor <- as.numeric(quantile(shape[supported],.05))
  use <- supported & shape>floor
  signal <- sweep(counts[use,,drop=FALSE],2L,colSums(counts),"/")
  expected <- shape[use]/sum(shape[use])
  ratio <- signal/expected
  bound <- apply(ratio,2L,quantile,probs=q,names=FALSE,type=7)
  list(value=bound,ratio=ratio,used=use,floor=floor)
}

# The historical exclusion extended each differential peak by 20 kb,
# including the 10 kb bin containing the right boundary.
near_differential <- function(grid,peaks) {
  flag <- logical(nrow(grid))
  for (chr in mouse_autosomes) {
    i <- which(grid$chrom==chr)
    x <- peaks[chrom==chr & label %in% c("up","down")]
    a <- pmax(x$start-20000L,0L)%/%10000L+1L
    b <- pmin((x$end+20000L)%/%10000L+1L,length(i))
    flag[i] <- cumsum(tabulate(a,length(i))-tabulate(b+1L,length(i)))>0
  }
  flag
}

# Keep the column order of the original sum over a few libraries.
# Reproducible tied decision boundaries matter more than the precision
# of the final means alone.
ordered_average <- function(x) {
  stopifnot(ncol(x)>0L)
  Reduce(`+`,lapply(seq_len(ncol(x)),function(j)x[,j]))/ncol(x)
}

invariant_bins <- function(log_cpm,eligible,meta,units,rule,near) {
  selected <- meta$unit %in% units
  control <- selected & meta$genotype=="ctrl"
  if (rule=="M9a") {
    # In the upper control quartile, keep the least variable quarter.
    # The adult rule also excludes neighborhoods of differential peaks.
    x <- log_cpm[,control,drop=FALSE]
    stopifnot(ncol(x)>=2L)
    mean <- ordered_average(x)
    centered <- (x-mean)^2
    sd <- sqrt(Reduce(`+`,lapply(seq_len(ncol(x)),function(j)centered[,j]))/(ncol(x)-1))
    first <- as.numeric(quantile(mean[eligible],.75))
    high <- eligible & mean>=first
    second <- as.numeric(quantile(sd[high],.25))
    use <- high & sd<=second & !near
  } else {
    # M9b selects large signals with a within-date shift close to the
    # median. It can be stable even when that median is far from zero.
    delta <- vapply(units,function(date) {
      i <- meta$unit==date
      ordered_average(log_cpm[,i & meta$genotype=="mut",drop=FALSE])-
        ordered_average(log_cpm[,i & meta$genotype=="ctrl",drop=FALSE])
    },numeric(nrow(log_cpm)))
    d <- ordered_average(delta)
    mean <- ordered_average(log_cpm[,selected,drop=FALSE])
    first <- median(mean[eligible])
    high <- eligible & mean>=first
    deviation <- abs(d-median(d[high]))
    second <- as.numeric(quantile(deviation[high],.25))
    use <- high & deviation<=second
  }
  list(tier=first,limit=second,high=high,use=use)
}

# Each held-out library contributes one estimate per split in which
# its collection was omitted. ESC has one control per pair, so it needs
# both controls to assess M9a variability. Explicitly flag that reuse.
held_scales <- function(x,grid,peaks,meta,rule) {
  adult <- meta$system[1L]=="adult"
  eligible <- grid$rf>=.5
  near <- if (adult) near_differential(grid,peaks) else rep(FALSE,nrow(x))
  np <- reticulate::import("numpy",convert=FALSE)
  cpm <- sweep(x,2L,meta$N,"/")*1e6
  log_cpm <- reticulate::py_to_r(np$log2(cpm+.5))
  units <- sort(unique(meta$unit),method="radix")
  choices <- combn(units,if(adult) 2L else 1L,simplify=FALSE)
  estimates <- matrix(NA_real_,nrow(meta),length(choices),dimnames=list(meta$name,NULL))
  decisions <- list()
  for (j in seq_along(choices)) {
    training <- choices[[j]]
    test <- !meta$unit %in% training
    reuse <- rule=="M9a" && sum(!test & meta$genotype=="ctrl")<2L
    fitted_on <- if (reuse) units else training
    design <- invariant_bins(log_cpm,eligible,meta,fitted_on,rule,near)
    share <- colSums(x[design$use,,drop=FALSE])/meta$N
    estimates[test,j] <- -log2(share[test])
    decisions[[j]] <- list(training=training,evaluated=units[!units %in% training],fit=fitted_on,
                           reuse=reuse,design=design)
  }
  list(scale=rowMeans(estimates,na.rm=TRUE),estimates=estimates,choices=decisions,near=near)
}

