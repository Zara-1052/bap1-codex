# 65_methylation_context/context_counts.R
# Align the union of observed positions across pools, or use all CpGs
# from the reference. A missing row contributes zero integer calls.
source("65_methylation_context/context_inputs.R")
tabix_sites <- function(chrom,ids,reference=NULL) {
  per_pool <- lapply(ids,quant_calls,chrom=chrom)
  observed <- sort(unique(unlist(lapply(per_pool,"[[","pos0"),use.names=FALSE)))
  pos <- if (is.null(reference)) observed else reference
  stopifnot(!is.unsorted(pos,strictly=TRUE))
  fields <- c("num_mC","num_hmC","num_modC","num_C","num_total")
  counts <- array(0L,c(length(pos),length(ids),5L),dimnames=list(NULL,ids,fields))
  for (j in seq_along(ids)) {
    x <- per_pool[[j]]
    i <- match(x$pos0,pos)
    if (anyNA(i)) {
      print(head(x[is.na(i),]))
      stop("Quant position absent from reference on chromosome ",chrom)
    }
    counts[i,j,] <- as.matrix(x[c("m","h","modified","unmodified","total")])
  }
  list(pos=pos,counts=counts,observed=observed)
}
# Stack interval starts and ends before accessing large site arrays.
# Each column gets one cumulative sum. Even when two query intervals
# overlap, each site in an interval is counted only once for that row.
interval_counts <- function(counts,depth,use,bounds,ids) {
  out <- list()
  for (pool in seq_along(ids)) {
    cells <- list(mc=counts[,pool,1],hmc=counts[,pool,2],modc=counts[,pool,3],n=depth[,pool])
    for (field in names(cells)) {
      values <- site_sum(cells[[field]][use],bounds)
      stopifnot(all(values>=0),max(values)<.Machine$integer.max)
      out[[paste0(ids[pool],"|",field)]] <- as.integer(values)
    }
  }
  as.data.frame(out,check.names=FALSE)
}
# The first comparison uses the laboratory result as a historical
# measurement for the same row. A difference is mutant minus control.
count_comparison <- function(d,meta) {
  ids <- meta$sample_id
  control <- meta$condition=="control"
  change <- function(mark) {
    f <- mark_fraction(d,mark,ids)
    rowMeans(f[,!control],na.rm=TRUE)-rowMeans(f[,control],na.rm=TRUE)
  }
  d$new_cov <- rowMeans(pool_matrix(d,"n",ids))/d$new_sites
  d$new_mc_delta <- change("mc")
  d$new_hmc_delta <- change("hmc")
  d
}
