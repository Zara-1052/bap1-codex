# 29_takei/regional_summary.R
# Convert spot intensities into per-region medians and strict threshold
# proportions. Keep the five cell types separate even when a group is empty.
source("29_takei/spot_groups.R")

# The same layout applies to all 26 channels within one sample.
regional_layout <- function(fields,grid) {
  group <- unlist(lapply(fields,"[[","group"),use.names=FALSE)
  weight <- unlist(lapply(fields,"[[","weight"),use.names=FALSE)
  counts <- Reduce(`+`,lapply(fields,"[[","cells"))
  n <- tabulate(group,nrow(grid))
  stopifnot(all((n==0L)==(counts==0L)))
  totals <- weight_by_region(weight,group,nrow(grid))
  stopifnot(all(abs(totals-counts)<1e-5+1e-7*counts))
  list(group=group,order=order(group,method="radix"),weights=weight,
       spots=n,cells=counts,rows=nrow(grid),fields=fields)
}

# Sorting once lets every marker use the same group boundaries. The
# marker medians retain the float32 representation of their spot columns.
# Nuclear distances and radial positions used double precision.
regional_marker <- function(value,marker,layout) {
  group <- layout$group
  stopifnot(length(value)==length(group),!any(is.infinite(value)))
  x <- data.table(g=group[layout$order],v=value[layout$order])
  medians <- x[,.(value=median(v,na.rm=TRUE)),by=g]
  center <- rep(NA_real_,layout$rows)
  center[medians$g] <- medians$value
  if (marker %in% markers) center <- float32(center)
  visible <- is.finite(value)
  n <- if (all(visible)) layout$spots else tabulate(group[visible],layout$rows)
  above <- visible & value>1.5
  hits <- tabulate(group[above],layout$rows)
  tied <- tabulate(group[visible & value==1.5],layout$rows)
  stopifnot(all(is.finite(center)==(n>0)))
  stats <- list(center,n,proportion(hits,n),tied)
  names(stats) <- paste0(c("","n__","above__","ties__"),marker)
  if (marker %in% paired_channels) {
    # Missing measurements in these six channels would need a new
    # denominator before a cell could count equally across channels.
    stopifnot(all(visible))
    numerator <- weight_by_region(layout$weights[above],group[above],layout$rows)
    stats[[paste0("equal_cell__",marker)]] <- proportion(numerator,layout$cells)
  }
  if (marker=="n_per_dist(um)") {
    for (distance in distances) {
      stats[[paste0("under_",distance)]] <- tabulate(group[visible & value<distance],layout$rows)
      stats[[paste0("equal_",distance)]] <- tabulate(group[visible & value==distance],layout$rows)
    }
  }
  stats
}

# Cross the two indicator variables on the same observed spot. Summing
# the four states recovers the region total under each weighting scheme.
coincidence <- function(di,other,tag,layout) {
  result <- list()
  states <- list(both=di & other,di_only=di & !other,other_only=!di & other,neither=!di & !other)
  for (name in names(states)) {
    keep <- states[[name]]
    ids <- layout$group[keep]
    counts <- tabulate(ids,layout$rows)
    cells <- weight_by_region(layout$weights[keep],ids,layout$rows)
    result[[paste0(tag,"_",name)]] <- proportion(counts,layout$spots)
    result[[paste0("cell_",tag,"_",name)]] <- proportion(cells,layout$cells)
  }
  for (prefix in c("","cell_")) {
    total <- Reduce(`+`,result[paste0(prefix,tag,"_",names(states))])
    stopifnot(all(abs(total[layout$spots>0]-1)<1e-6))
  }
  result
}

