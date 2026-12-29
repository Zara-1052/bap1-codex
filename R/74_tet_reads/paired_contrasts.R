# 74_tet_reads/paired_contrasts.R
# Contrast order for the full libraries. The two WT comparisons
# share the same TKO. Differences across groups or windows use
# the same chromosome assignments on both sides.
source("74_tet_reads/common_positions.R")

direct_sums <- function(kind,folder=Sys.getenv("BAP1_DIRECT_SUMS",file.path(direct_root,"sums"))) {
  stopifnot(kind %in% c("position","bins"))
  parts <- lapply(chromosomes,function(chr) readRDS(file.path(folder,paste0(chr,".rds")))[[kind]])
  dplyr::bind_rows(parts)
}
comparison_groups <- function() {
  data.frame(group=c("tails_strong_loss","paired_strong_loss","pc_late","pc_late_p7_0",
       "pc_late_p7_0_distal","pc_late","frank_late","gc_late","gc_late_pc_late",
       "frank_early_pc_late","gc_early_pc_late","long_both","long_both","Brd",
       "active_pc_h_high","active_ba_h_high"),
     subtract=c("tails_weak_loss","paired_weak_loss","pc_early","pc_late_p7_2",
       "pc_both_p7_2_distal","pc_both","frank_early","gc_early","gc_late_pc_neither",
       "frank_late_pc_early","gc_late_pc_early","long_neither","shorter_both","Etv",
       "active_pc_h_low","active_ba_h_low"))
}
# Proportions enter as columns in OxBS, BS pairs. The equal-control
# comparison averages the separate fractions. The last comparison
# estimates WT2 minus WT1 with no TKO subtraction.
chemical_differences <- function(proportions) {
  y <- proportions*100
  tk <- y[,1:2,drop=FALSE]
  wt <- y[,3:4,drop=FALSE]
  if (ncol(y)==6L) {
    wt2 <- y[,5:6,drop=FALSE]
    pairs <- list(vs_WT1=tk-wt,vs_WT2=tk-wt2,vs_mean=tk-(wt+wt2)/2,WT2_WT1=wt2-wt)
  } else pairs <- list(vs_comparator=tk-wt)
  signals <- lapply(names(pairs),function(tag) {
    difference <- pairs[[tag]]
    out <- cbind(difference,difference[,2]-difference[,1])
    colnames(out) <- paste(tag,c("m","s","h"))
    out
  })
  do.call(cbind,signals)
}

# Explicitly expand the autosomes. Several single-gene examples
# contribute on only one chromosome. Keep their point estimates.
same_positions <- function(x,draws) {
  six <- x$support[1] %in% c("strand6","dyad6")
  cols <- if (six) pc_channels else c("tkOx","tkBs","refOx","refBs")
  idx <- match(x$chrom,chromosomes)
  stopifnot(!anyNA(idx),!anyDuplicated(idx))
  n <- numeric(19)
  n[idx] <- x$n
  den <- drop(draws %*% n)
  if (den[1]<1) return(NULL)
  den[den==0] <- NA_real_
  total <- matrix(0,19L,length(cols),dimnames=list(NULL,cols))
  total[idx, ] <- as.matrix(x[cols])
  effects <- chemical_differences((draws %*% total)/den)

  # Projection subtracts clipped means. Conflict counts the
  # difference in the percentage of sites where BS falls below OxBS.
  for (measure in c("projected","one_each","conflict")) {
    control <- if (six) (x[[paste0("wt1_",measure)]]+x[[paste0("wt2_",measure)]])/2 else
                            x[[paste0("comparator_",measure)]]
    delta <- numeric(19L)
    delta[idx] <- x[[paste0("tk_",measure)]]-control
    effects <- cbind(effects,100*drop(draws %*% delta)/den)
    test <- if (six) "vs_mean" else "vs_comparator"
    colnames(effects)[ncol(effects)] <- paste(test,measure)
  }
  list(values=effects,meta=list(n=den[1],blocks=sum(n>0)))
}

# Same draw, same effect, different window or group. The smaller
# support is a reporting convention, not the size of an intersection.
paired_difference <- function(x,y) {
  stopifnot(identical(colnames(x$values),colnames(y$values)))
  list(values=x$values-y$values,meta=list(n=min(x$meta$n,y$meta$n),
                                       blocks=min(x$meta$blocks,y$meta$blocks)))
}
direct_interval <- function(estimate,min_positions=50L,min_chromosomes=10L) {
  draws <- estimate$values[-1, ,drop=FALSE]
  meta <- estimate$meta
  limits <- matrix(NA_real_,ncol(draws),2L)
  if (meta$n>=min_positions && meta$blocks>=min_chromosomes) {
    valid <- colSums(!is.finite(draws))==0
    if (any(valid)) limits[valid, ] <- chromosome_limits(draws[,valid,drop=FALSE])
  }
  tags <- strsplit(colnames(draws)," ",fixed=TRUE)
  data.frame(meta,contrast=vapply(tags,"[","",1L),mark=vapply(tags,"[","",2L),
             value=estimate$values[1, ],lo=limits[,1],hi=limits[,2],row.names=NULL)
}

# A collection contains either a gene body or the two anchor
# windows for each group. Do the spatial comparison inside each
# class before comparing the two classes with each other.
compare_panels <- function(sets,comparisons) {
  out <- list()
  for (group in names(sets)) {
    d <- sets[[group]]
    if (all(c("core","flank") %in% names(d))) {
      d$coreMinusFlank <- paired_difference(d$core,d$flank)
      sets[[group]] <- d
    }
    for (win in names(d)) out[[paste(group,win)]] <- data.frame(group,window=win,
              subtract="none",direct_interval(d[[win]]))
  }
  for (j in seq_len(nrow(comparisons))) {
    group <- comparisons$group[j]
    subtract <- comparisons$subtract[j]
    left <- sets[[group]]
    right <- sets[[subtract]]
    for (win in intersect(names(left),names(right))) {
      estimate <- paired_difference(left[[win]],right[[win]])
      out[[paste(group,subtract,win)]] <- data.frame(group,window=win,subtract,
                                                        direct_interval(estimate))
    }
  }
  dplyr::bind_rows(out)
}
