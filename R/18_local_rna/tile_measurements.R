# 18_local_rna/tile_measurements.R
# Count fragments, splice boundaries and aligned bases for 18a windows.
# Run with Rscript 17_introns/section_17b_aligned_pairs.R after 18a.
# See 17_introns/paired_alignments.R for the shared read filter and CIGAR code.

# For aligned bases count each position once per fragment, even when a
# short insert makes the mates overlap. Sort by fragment, then left edge.
# Trim each block up to the farthest previous end in that same fragment.
# Putting successive chromosomes' worth of space between fragment IDs lets
# a single cumulative maximum restart at every fragment. All integer keys fit
# in double precision, checked against the chromosome size on entry.
union_blocks <- function(blocks,fragment,plus,chrom_length) {
  id <- fragment[blocks$read]
  order <- order(id,blocks$start,blocks$end,method = "radix")
  start <- blocks$start[order]
  end <- blocks$end[order]
  id <- id[order]
  strand <- plus[blocks$read[order]]
  step <- as.numeric(chrom_length) + 1
  stopifnot(all(start >= 0 & end <= chrom_length),max(id) * step < 2^53 - step)
  offset <- id * step
  prior <- c(0,head(cummax(end + offset), -1L)) - offset
  start <- pmax(start,prior)
  keep <- start < end
  list(id = id[keep],plus = strand[keep],start = start[keep],end = end[keep])
}

tile_measurements <- function(reads, blocks, pairs, sites, chrom_length) {
  # Each 500 bp tile corresponds to two central 250 bp base bins.
  # A mapped singleton is eligible here. Pair consistency was checked by
  # pair_indices after the local MAPQ filter.
  union <- union_blocks(blocks,pairs$fragment,reads$plus,chrom_length)
  nbin <- ceiling(chrom_length / 250)
  ntile <- ceiling(chrom_length / 500)
  tile_at_site <- sites$start %/% 500 + 1L
  counts <- junctions <- matrix(0L,nrow(sites),2L,dimnames = list(NULL,c("+","-")))
  profiles <- array(0L,dim = c(nrow(sites),2L,16L),dimnames = list(NULL,c("+","-"),NULL))
  splice <- supported_splices(reads)
  for (strand in 1:2) {
    use <- union$plus == (strand == 1L)
    left <- union$start[use]
    right <- union$end[use]
    # Expand a block only when it crosses a bin edge. At an exact boundary
    # its exclusive right coordinate belongs to the following bin.
    first <- floor(left / 250)
    last <- floor((right-1L) / 250)
    n <- as.integer(last-first+1L)
    index <- rep(seq_along(n),n)
    bin <- first[index] + sequence(n) - 1L
    covered <- pmin(right[index],(bin+1)*250) - pmax(left[index],bin*250)
    base <- integer(nbin)
    values <- rowsum(covered,bin+1L,reorder = FALSE)
    base[as.integer(rownames(values))] <- as.integer(values[,1])
    # Start 2 kb upstream of the midpoint. Array columns 8 and 9 span the
    # 500 bp core, including its left endpoint and excluding its right one.
    mid <- (sites$start + 250) %/% 250
    for (j in 1:16) profiles[,strand,j] <- base[mid - 8L + j]

    # A fragment that visits multiple bins counts only once per
    # 500 bp tile. Adjacent equal fragment/tile keys arise after sorting.
    tile <- floor(bin / 2) + 1L
    fragment <- union$id[use][index]
    new <- c(TRUE, diff(fragment) != 0 | diff(tile) != 0)
    counts[,strand] <- tabulate(tile[new],nbins = ntile)[tile_at_site]

    # Either end of an adequately supported intron contributes. Multiple
    # junction endpoints in the same fragment and tile count only once.
    use_j <- reads$plus[splice$read] == (strand == 1L)
    endpoints <- c(splice$left[use_j],splice$right[use_j])
    endpoint_tile <- floor(endpoints / 500) + 1L
    endpoint_fragment <- rep(pairs$fragment[splice$read[use_j]],2)
    unique_pair <- !duplicated(as.numeric(endpoint_fragment) * ntile + endpoint_tile)
    junctions[,strand] <- tabulate(endpoint_tile[unique_pair],nbins = ntile)[tile_at_site]
  }
  stopifnot(all((counts > 0L) == (profiles[,,8] + profiles[,,9] > 0L)))
  list(n = counts,j = junctions,b = profiles)
}
