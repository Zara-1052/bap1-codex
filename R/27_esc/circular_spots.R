# 27_esc/circular_spots.R
# Draw one paired block per stratum from a normalized SRA archive.
# Each consecutive run of spot IDs is inclusive. A block crossing
# a stratum boundary resumes at the start of the same stratum.
# Return rows in archive order so both mates keep the same name.
choose_blocks <- function(id,n,seed=64863L,strata=16L,block_size=125000L) {
  np <- reticulate::import("numpy",convert=FALSE)
  random <- np$random$default_rng(list(seed,as.integer(sub("^SRR","",id))))
  cuts <- floor((0:strata)*as.numeric(n)/strata)
  stopifnot(all(diff(cuts)>=block_size))
  result <- list()
  for (i in seq_len(strata)) {
    low <- as.integer(cuts[i]+1L)
    high <- as.integer(cuts[i+1L])
    first <- as.integer(reticulate::py_to_r(random$integers(low,high+1L)))
    last <- first+block_size-1L
    starts <- first
    ends <- min(last,high)
    if (last>high) {
      starts <- c(low,first)
      ends <- c(low+last-high-1L,high)
    }
    result[[i]] <- data.table(run=id,stratum=i-1L,start=starts,end=ends,n=ends-starts+1L)
  }
  ranges <- rbindlist(result)
  stopifnot(all(ranges[,sum(n),by=stratum]$V1==block_size),
            all(head(ranges$end,-1L)<tail(ranges$start,-1L)))
  ranges
}

