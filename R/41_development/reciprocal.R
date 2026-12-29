# 41_development/reciprocal.R
# Given zero-based base positions, compare the same base in both assemblies.
# Keep an explicit row number through split, unmapped and reversed intervals.
lift_base <- function(x, chain) {
  query <- GenomicRanges::GRanges(x$chrom, IRanges::IRanges(x$center + 1L, width = 1L),
                                  strand = x$strand)
  mapped <- rtracklayer::liftOver(query, chain)
  keep <- which(lengths(mapped) == 1L)
  hit <- unlist(mapped[keep], use.names = FALSE)
  stopifnot(all(BiocGenerics::width(hit) == 1L))
  data.frame(id = x$id[keep], chrom = as.character(GenomeInfoDb::seqnames(hit)),
             center = BiocGenerics::start(hit) - 1L, strand = as.character(BiocGenerics::strand(hit)))
}
reciprocal_positions <- function(sites, forward, reverse) {
  origins <- data.frame(id = seq_len(nrow(sites)), chrom = sites$chrom,
                        center = as.integer(sites$center), strand = "+")
  mapped <- lift_base(origins, forward)
  back <- lift_base(mapped, reverse)
  exact <- back$chrom == origins$chrom[back$id] & back$center == origins$center[back$id] &
    back$strand == origins$strand[back$id]
  reciprocal <- mapped[mapped$id %in% back$id[exact], ]
  stopifnot(!anyDuplicated(reciprocal$id))

  # A peak center can return to itself despite an indel in a flank. Check
  # both boundaries on the mapped strand and allow at most five bases drift.
  conserved <- function(offset) {
    shifted <- origins
    shifted$center <- shifted$center + offset
    flank <- lift_base(shifted, forward)
    j <- match(reciprocal$id, flank$id)
    expected <- ifelse(reciprocal$strand == "+", offset, -offset)
    !is.na(j) & flank$chrom[j] == reciprocal$chrom & flank$strand[j] == reciprocal$strand &
      abs(flank$center[j] - reciprocal$center - expected) <= 5L
  }
  reciprocal$ok401 <- conserved(-200L) & conserved(200L)
  reciprocal$ok2k <- reciprocal$ok401 & conserved(-1000L) & conserved(1000L)
  # Keep failed round trips as missing, distinct from failed spacing tests.
  reciprocal[match(origins$id, reciprocal$id), c("chrom","center","strand","ok401","ok2k")]
}
