# 29_dna_counts/dyad_measurements.R
# The aligned 01c arrays carry five counts per site per pool.
# Retain the parent position in the original mm10 chromosome grid.
source("shared/measurements.R")
fields <- c("num_mC","num_hmC","num_modC","num_C","num_total")
policies <- c("legacy","legacy_kept","equal","pooled","mean10","each5","each5_80")

# Return the original indices and a compact record for each selected
# CpG, so overlapping windows can reuse measurements without counting
# the positions twice in a chromosome-wide discrepancy table.
dyad_membership <- function(sites,regions) {
  old <- which(sites$common)
  bounds <- site_bounds(sites$pos[old],regions$start,regions$end)
  occurrences <- sequence(bounds$n,from=bounds$left+1L)
  touched <- sort.int(unique(occurrences),method="radix")
  id <- match(occurrences,touched)
  interval <- rep(seq_len(nrow(regions)),bounds$n)
  stopifnot(length(id)==sum(bounds$n),!anyNA(id))
  list(index=old[touched],region=interval,site=id)
}
# Extract only the common sites touched by these windows. Count
# fields and sample identity are checked before concatenating ages.
window_counts <- function(chr,ids,samples) {
  answer <- array(0L,c(length(ids),nrow(samples),length(fields)),
                 dimnames=list(NULL,samples$sample_id,fields))
  for (age in c("P12","adult")) {
    raw <- read_counts(age,chr)
    slots <- which(samples$stage==age)
    stopifnot(identical(dimnames(raw)[[2L]],samples$sample_id[slots]),
       identical(dimnames(raw)[[3L]],fields),is.integer(raw))
    answer[,slots,] <- raw[ids,,,drop=FALSE]
  }
  answer
}
