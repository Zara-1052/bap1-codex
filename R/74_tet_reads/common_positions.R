# 74_tet_reads/common_positions.R
# All strands are aligned to the plus-strand C grid from 70b. Site
# indices are one-based in R. Each dyad has rows 2*i-1 (+) and 2*i (-).
source("73_prefix_comparisons/read_windows.R")
source("73_prefix_comparisons/transfer_groups.R")
source("69_strand_index/whole_library.R")
direct_root <- "74_tet_reads"
direct_tables <- file.path(direct_root,"tables")
direct_modes <- c(pc_policies,"r1_or_r2")
direct_windows <- function() readRDS(file.path(direct_tables,"windows.rds"))
direct_sets <- function(chr) readRDS(file.path(direct_root,"dyads",paste0(chr,".rds")))
strand_rows <- function(dyad) as.vector(rbind(2L*dyad-1L,2L*dyad))

# A chromosome's dyads are ordered and unique. Take the union even
# across genes with overlapping coordinates. In any single panel a
# core takes priority over *all* flanks. Preserve empty windows.
covered_dyads <- function(pos,intervals) {
  edge <- site_bounds(pos,intervals$start,intervals$end)
  keep <- edge$n>0L
  if (!any(keep)) return(integer())
  hits <- sequence(edge$n[keep],from=edge$left[keep]+1L)
  sort(unique(hits),method="radix")
}
class_positions <- function(pos,windows) {
  stopifnot(!is.unsorted(pos,strictly=TRUE))
  groups <- split(windows,windows$group)
  results <- list()
  for (name in names(groups)) {
    panel <- groups[[name]]
    assigned <- integer()
    for (window in sort(unique(panel$window),method="radix")) {
      hit <- covered_dyads(pos,panel[panel$window==window, ])
      used <- hit %in% assigned
      key <- paste(name,window)
      results[[key]] <- list(group=name,window=window,index=hit[!used],removed=sum(used))
      assigned <- c(assigned,hit[!used])
    }
  }
  results
}
