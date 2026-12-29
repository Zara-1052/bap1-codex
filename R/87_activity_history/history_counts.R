# 87_activity_history/history_counts.R
# Here even spans use the left center, matching the historical
# collection study. Do not substitute the 80d right-center convention.
source("shared/formats.R")
source("shared/precision.R")
history_root <- "87_activity_history"
history_tables <- file.path(history_root,"tables")
history_counts <- file.path(history_root,"counts")
history_work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
load_history <- function(name) readRDS(file.path(history_tables,paste0(name,".rds")))
# Count closed intervals of 1,001 bp. Wider measurements explicitly
# exclude the inner interval rather than splitting on a histogram bin.
summit_count <- function(mid,centers,width) {
  findInterval(centers+width,mid)-findInterval(centers-width,mid,left.open=TRUE)
}
# A fragment can overlap more than one window. Deduplicate endpoints
# across all retained pairs of the same chromosome after filtering.
measure_history <- function(f,sites,assay) {
  stopifnot(!anyNA(f),all(f$ch %in% 1:19),all(f$span>=1L & f$span<=65535L))
  inner <- if (assay=="ac") 2000L else 1000L
  outer <- if (assay=="ac") 10000L else 3000L
  all <- core <- flanks <- integer(nrow(sites))
  total <- integer(19)
  if (is.unsorted(f$ch)) f <- f[order(f$ch,method="radix"), ]
  edges <- c(0L,findInterval(1:19,f$ch))
  for (k in 1:19) {
    rows <- (edges[k]+1L):edges[k+1L]
    ix <- which(sites$chrom==paste0("chr",k))
    left <- as.integer(f$left[rows])
    span <- as.integer(f$span[rows])
    mid <- left+(span-1L)%/%2L
    stopifnot(min(mid)>=0L,max(mid)<250000000L)
    centers <- sites$center[ix]
    high <- which(f$mapq[rows]>=30L)
    # span fits in 16 bits. The packed key is below 2^53, exact as
    # an R double. Thus no two different endpoint pairs collide.
    key <- left[high]*65536+span[high]
    retained <- high[!duplicated(key)]
    filtered <- sort.int(mid[retained],method="radix")
    total[k] <- length(filtered)
    all[ix] <- summit_count(sort.int(mid,method="radix"),centers,500L)
    core[ix] <- summit_count(filtered,centers,500L)
    flanks[ix] <- summit_count(filtered,centers,outer)-summit_count(filtered,centers,inner)
    # Direct inclusive comparison in the middle row on each autosome.
    j <- length(ix)%/%2L+1L
    distance <- abs(filtered-centers[j])
    stopifnot(sum(distance<=500L)==core[ix[j]],sum(distance>inner & distance<=outer)==flanks[ix[j]])
  }
  list(all=all,core=core,flanks=flanks,total=sum(total),proper=nrow(f))
}
