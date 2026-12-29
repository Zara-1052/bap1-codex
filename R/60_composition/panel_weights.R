# 60_composition/panel_weights.R
# Each eligible locus contributes equally within a set. Within the locus
# each eligible CpG has equal mass. Used by 60g and later sensitivity tests.
# From research/R run   Rscript 60_composition/section_60g_locus_weights.R

chromosome_step <- 2^28
grid_position <- function(chrom,start) match(chrom,autosomes)*chromosome_step+start

# Return every dyad occurrence, retaining repeated positions in overlapping
# loci. A pair of flanks shares a single locus ID and one denominator.
window_sites <- function(reference,lo,hi,group = seq_along(lo),expected = NULL) {
  stopifnot(all(lo < hi),length(lo) == length(hi),length(group) == length(lo))
  left <- findInterval(lo-1,reference)
  right <- findInterval(hi-1,reference)
  sizes <- right-left
  id <- rep(group,sizes)
  site <- rep(left,sizes)+sequence(sizes)
  n <- tabulate(id,nbins = max(group))
  if (any(n == 0L)) stop("No dyads for input locus ",which(n == 0L)[1])
  if (!is.null(expected) && any(n != expected)) {
    i <- which(n != expected)[1]
    stop("Dyad count at locus ",i," is ",n[i],", expected ",expected[i])
  }
  list(locus = id,slot = site,n = n)
}
focal_positions <- function(reference,d) {
  center <- grid_position(d$chrom,d$center)
  core <- window_sites(reference,center-200L,center+201L,expected = d$n_core)
  flank <- window_sites(reference,c(center-2000L,center+501L),c(center-500L,center+2001L),
                        rep(seq_along(center),2L),d$n_flank)
  list(core = core,flank = flank)
}

# When support changes, recount before averaging. A retained dyad inherits
# the new 1/n_i weight for its locus. A previously shared dyad can still
# contribute to several loci.
restrict_positions <- function(occurrences,available) {
  keep <- available[occurrences$slot]
  locus <- occurrences$locus[keep]
  list(locus = locus,slot = occurrences$slot[keep],n = tabulate(locus,nbins = length(occurrences$n)))
}
pooled_sites <- function(panel,occurrences,selected = occurrences$n > 0L) {
  n <- occurrences$n[selected]
  stopifnot(length(n) > 0L,all(n > 0L))
  keep <- selected[occurrences$locus]
  locus <- occurrences$locus[keep]
  slot <- occurrences$slot[keep]
  sorted <- order(slot,locus,method = "radix")
  slot <- slot[sorted]
  share <- 1/occurrences$n[locus[sorted]]
  first <- !duplicated(slot)
  if (all(first)) total <- share else total <- rowsum(share,cumsum(first),reorder = FALSE)[,1]
  weight <- total/length(n)
  stopifnot(abs(sum(weight)-1) < 1e-8,sum(n) == length(slot))
  info <- data.frame(panel,n_loci = length(n),n_sites = sum(n),distinct = sum(first),median_CGs = median(n))
  list(info = info,slot = slot[first],weight = weight)
}

# The sparse matrix has dyads in rows and target sets in columns.
# A dot product gives the weighted estimate for a complete library.
dyad_weights <- function(groups,n_sites) {
  entries <- vapply(groups,function(x) length(x$slot),integer(1))
  labels <- vapply(groups,function(x) x$info$panel,character(1))
  stopifnot(!anyDuplicated(labels))
  index <- unlist(lapply(groups,"[[","slot"),use.names = FALSE)
  weights <- unlist(lapply(groups,"[[","weight"),use.names = FALSE)
  result <- Matrix::sparseMatrix(i = index,p = c(0L,cumsum(entries)),x = weights,
     dims = c(n_sites,length(groups)),dimnames = list(NULL,unname(labels)),repr = "C")
  stopifnot(max(abs(Matrix::colSums(result)-1)) < 1e-8)
  result
}

# First require a qualifying core and qualifying flanks at the same site.
# For the 25 kb bins, retain any supported position in the assigned bin.
pool_targets <- function(reference,assays,bins,available = NULL) {
  groups <- list()
  for (name in names(assays)) {
    d <- assays[[name]]
    positions <- focal_positions(reference,d)
    if (!is.null(available)) positions <- lapply(positions,restrict_positions,available = available)
    eligible <- positions$core$n > 0L & positions$flank$n > 0L
    for (region in c("core","flank")) {
      panel <- paste(name,region,sep = "_")
      groups[[panel]] <- pooled_sites(panel,positions[[region]],eligible)
    }
  }
  for (name in names(bins)) {
    d <- bins[[name]]
    lo <- grid_position(d$chrom,d$start)
    positions <- window_sites(reference,lo,lo+25000L,expected = d$ncg)
    if (!is.null(available)) positions <- restrict_positions(positions,available)
    groups[[name]] <- pooled_sites(name,positions)
  }
  groups
}
