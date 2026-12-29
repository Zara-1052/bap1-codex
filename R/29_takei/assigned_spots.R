# 29_takei/assigned_spots.R
# Calculate counts for one field. The higher-level section chooses the
# threshold rule after checking the published marker and edge fractions.
source("29_takei/spot_groups.R")

assigned_field <- function(path,local,loci,bins,n_groups) {
  x <- field_positions(path,local,loci,bins)
  eligible <- which(!is.na(x$region))
  label <- x$dbscan_ldp_nbr_allele
  stopifnot(all(label[eligible]==-1 | label[eligible]>0))
  use <- eligible[label[eligible]>0]
  group <- x$region[use]
  w <- cell_weights(group,x$cellID[use],n_groups)
  stopifnot(all(abs(weight_by_region(w$weight,group,n_groups)-w$cells)<1e-6))
  tally <- function(flag) tabulate(group[flag],n_groups)
  weighted <- function(flag) weight_by_region(w$weight[flag],group[flag],n_groups)
  stats <- list(spots=tabulate(group,n_groups),cells=w$cells)
  for (k in channels) {
    value <- read_parquet(path,k)[[k]][use]
    stopifnot(all(is.finite(value)))
    stats[[paste0("above__",k)]] <- tally(value>1.5)
    stats[[paste0("ties__",k)]] <- tally(value==1.5)
    if (k %in% paired_channels) {
      stats[[paste0("equal_cell__",k)]] <- weighted(value>1.5)
      stats[[paste0("inclusive_cell__",k)]] <- weighted(value>=1.5)
    }
    if (k=="n_per_dist(um)") for (d in distances) {
      stats[[paste0("under_",d)]] <- tally(value<d)
      stats[[paste0("equal_",d)]] <- tally(value==d)
    }
    if (k=="H3K27me2") me2 <- value
    if (k=="H3K27me3") me3 <- value
  }
  # Each spot is counted just once in the four joint categories.
  for (rule in c("strict","inclusive")) {
    a <- if (rule=="strict") me2>1.5 else me2>=1.5
    b <- if (rule=="strict") me3>1.5 else me3>=1.5
    states <- list(di_only=a & !b,both=a & b,other_only=!a & b,neither=!a & !b)
    for (key in names(states)) {
      stats[[paste0(rule,"_tri_",key)]] <- tally(states[[key]])
      stats[[paste0(rule,"_cell_tri_",key)]] <- weighted(states[[key]])
    }
  }
  cat(basename(path),length(eligible),"all,",length(use),"assigned\n")
  as.matrix(as.data.table(stats))
}

# Convert counts to fractions after pooling. The geometric thresholds
# remain counts so the denominator can be changed explicitly downstream.
assigned_profile <- function(grid,counts,rule) {
  n <- counts[,"spots"]
  cells <- counts[,"cells"]
  result <- list(spots=n,cells=cells)
  for (k in channels) {
    above <- paste0("above__",k)
    hits <- counts[,above]
    if (rule=="inclusive") hits <- hits+counts[,paste0("ties__",k)]
    result[[above]] <- proportion(hits,n)
    if (k %in% paired_channels) {
      source <- if (rule=="inclusive") "inclusive_cell__" else "equal_cell__"
      result[[paste0("equal_cell__",k)]] <- proportion(counts[,paste0(source,k)],cells)
    }
  }
  for (prefix in c("","cell_")) {
    keys <- paste0(prefix,"tri_",c("di_only","both","other_only","neither"))
    den <- if (prefix=="") n else cells
    numerators <- counts[,paste0(rule,"_",keys)]
    stopifnot(all(abs(rowSums(numerators)-den)<1e-7))
    for (i in seq_along(keys)) result[[keys[i]]] <- proportion(numerators[,i],den)
  }
  for (k in distances) for (prefix in c("under_","equal_")) {
    name <- paste0(prefix,k)
    result[[name]] <- counts[,name]
  }
  cbind(grid,as.data.table(result))
}

