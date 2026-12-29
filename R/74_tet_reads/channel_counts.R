# 74_tet_reads/channel_counts.R
# Keep methylated (OxBS) and total modified (BS) counts separate.
# A 0 in C with a non-zero n is a measurement. n=0 is missing.
source("74_tet_reads/common_positions.R")

# Return two matrices with one column per run and alternate rows
# for the two strands. The R1-or-R2 rule acts BEFORE taking dyad sums.
channel_counts <- function(chr,mode,n_dyads,root=pc_count_root()) {
  stopifnot(mode %in% direct_modes)
  coverage <- retained <- matrix(0L,2L*n_dyads,length(pc_runs),dimnames=list(NULL,pc_channels))
  for (i in seq_along(pc_runs)) {
    file <- pc_file(chr,pc_runs[i],root)
    if (mode=="r1_or_r2") {
      pair <- read_npz(file,c("r1","r2"))
      x <- prefer_first_mate(pair$r1,pair$r2)
    } else x <- read_npz(file,mode)[[1]]
    if (!all(dim(x)==c(2L*n_dyads,2L)) || anyNA(x) || min(x)<0) stop("Invalid count array ",file," ",mode)
    coverage[,i] <- as.integer(x[,1]+x[,2])
    retained[,i] <- as.integer(x[,2])
  }
  list(n=coverage,C=retained)
}

# A dyad estimate is the fraction after summing counts over both
# strands, including a dyad covered on different strands across runs.
dyad_counts <- function(strands) {
  add <- function(x) {
    plus <- seq.int(1L,nrow(x),by=2L)
    x[plus, ,drop=FALSE]+x[plus+1L, ,drop=FALSE]
  }
  list(n=add(strands$n),C=add(strands$C))
}
# In a pooled control a BS read and an OxBS read need not come
# from the same WT animal. This broadens support and changes weights.
pool_controls <- function(channels) {
  collapse <- function(x) {
    combined <- cbind(x[,1:2,drop=FALSE],x[,3:4,drop=FALSE]+x[,5:6,drop=FALSE])
    colnames(combined) <- c("tkOx","tkBs","refOx","refBs")
    combined
  }
  list(n=collapse(channels$n),C=collapse(channels$C))
}
shared_channels <- function(n,minimum=1L) {
  keep <- n[,1]>=minimum
  for (j in 2:ncol(n)) keep <- keep & n[,j]>=minimum
  keep
}

# Return count matrices for the six exact comparisons. Both
# separate-control comparisons have the same column names so the
# support label must accompany every output row.
direct_support <- function(strands) {
  dyads <- dyad_counts(strands)
  single <- function(index) {
    two <- function(x) {
      result <- x[,c(1:2,index),drop=FALSE]
      colnames(result) <- c("tkOx","tkBs","refOx","refBs")
      result
    }
    list(n=two(dyads$n),C=two(dyads$C))
  }
  pooled <- pool_controls(dyads)
  out <- list(strand6=strands,dyad6=dyads,dyad4_wt1=single(3:4),
              dyad4_wt2=single(5:6),dyad4_pool=pooled,dyad4_pool_depth2=pooled)
  for (key in names(out)) {
    minimum <- if (key=="dyad4_pool_depth2") 2L else 1L
    out[[key]]$ok <- shared_channels(out[[key]]$n,minimum)
  }
  out
}
