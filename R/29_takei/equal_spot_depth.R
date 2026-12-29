# 29_takei/equal_spot_depth.R
# Use the historical random-number stream for the DNA spot comparison.
# The cell roster, ordering, inclusion rules and counts are applied in R.
source("29_takei/image_regions.R")
competitors <- c("Bergmann","Purkinje")
sampling_seed <- 781652L
n_draws <- 12L

# Build lists of observation numbers for one cell within one field.
# The original row numbers used for the sampling receipt start at
# zero AFTER restricting to the two named cell types.
pair_roster <- function(d,alternative,inclusive=FALSE) {
  x <- d[cell_type %in% c("Granule",alternative)]
  ids <- sort(unique(x$cellID))
  index <- match(x$cellID,ids)
  counts <- tabulate(index,length(ids))
  cells <- x$cell_type[match(ids,x$cellID)]
  stopifnot(all(cells[index]==x$cell_type))
  roster <- list(which(cells=="Granule"),which(cells==alternative))
  n <- min(lengths(roster))
  if (!n) stop("Missing paired cell population for ",alternative)
  position <- split(seq_len(nrow(x)),factor(index,levels=seq_along(ids)))
  signal <- as.matrix(x[,..primary_channels])
  detected <- if (inclusive) signal>=1.5 else signal>1.5
  stopifnot(!anyNA(detected))
  list(ids=ids,counts=counts,rows=position,roster=roster,num=n,cell=cells,
       bin=x$bin_number,positive=detected)
}

# Match the number of cells within each field before matching their
# individual spot depths. Even when keeping all cells in one group,
# draw their order so ties in depth preserve the sampled order.
sample_pairs <- function(frame,alternative,iteration,r,f) {
  np <- reticulate::import("numpy",convert=FALSE)
  seed <- as.list(as.integer(c(sampling_seed,r,f,iteration,match(alternative,competitors)-1L)))
  rng <- np$random$default_rng(seed)
  take <- function(rows,n) {
    positions <- array_from_file(rng$choice(as.integer(length(rows)),size=as.integer(n),replace=FALSE))
    rows[as.integer(positions)+1L]
  }
  selected <- lapply(frame$roster,function(group) {
    chosen <- take(group,frame$num)
    chosen[order(frame$counts[chosen],method="radix")]
  })
  first <- selected[[1L]]
  other <- selected[[2L]]
  keep <- pmin(frame$counts[first],frame$counts[other])
  pairs <- data.table(contrast=alternative,draw=iteration,rep=r,fov=f,
      granule_cell=frame$ids[first],matched_cell=frame$ids[other],spots=keep,
      granule_available=frame$counts[first],matched_available=frame$counts[other])
  stopifnot(!anyDuplicated(pairs$granule_cell),!anyDuplicated(pairs$matched_cell),all(keep>0L))
  output <- list(vector("list",frame$num),vector("list",frame$num))
  for (j in seq_len(frame$num)) for (arm in 1:2) {
    id <- selected[[arm]][j]
    available <- frame$rows[[id]]
    output[[arm]][[j]] <- if (length(available)==keep[j]) available else take(available,keep[j])
  }
  chosen <- lapply(output,unlist,use.names=FALSE)
  stopifnot(all(lengths(chosen)==sum(keep)))
  list(rows=chosen,pairs=pairs)
}

# Return total and above-threshold counts, preserving all 12,562
# region labels even if a sample misses some of them altogether.
spot_totals <- function(frame,rows,n_bin) {
  bin <- frame$bin[rows]+1L
  tally <- vapply(seq_along(primary_channels),function(j) {
    yes <- frame$positive[rows,j]
    tabulate(bin[yes],n_bin)
  },integer(n_bin))
  n <- tabulate(bin,n_bin)
  stopifnot(all(tally<=n),sum(n)==length(rows))
  cbind(n,tally)
}
# A compact identity record allows the exact selected rows and
# regions to be compared without storing millions of repeated IDs.
spot_hash <- function(x) digest::digest(writeBin(as.integer(x),raw(),size=4L,endian="little"),
                                       algo="sha256",serialize=FALSE)
