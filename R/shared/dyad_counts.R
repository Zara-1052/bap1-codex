# shared/dyad_counts.R
# Align the two raw releases with the common-site definition from chapter 01.
# Rows are reference CpGs and columns are pools. Return only common sites
# with an observed denominator of classified cytosines in every pool.
source("shared/measurements.R")
source("shared/age_effects.R")
common_dyads <- function(chr, pools = dna_pools()) {
  site <- read_sites(chr)
  position <- site$pos
  valid <- site$common
  first <- read_counts("P12",chr)
  last <- read_counts("adult",chr)
  field <- function(name) cbind(first[,,name],last[,,name])
  depth <- field("num_modC") + field("num_C")
  stopifnot(nrow(depth) == length(position),identical(colnames(depth),pools$sample_id))
  valid <- valid & rowSums(depth <= 0L) == 0L
  counts <- list(mc = field("num_mC")[valid, ],hmc = field("num_hmC")[valid, ],
                 total = field("num_modC")[valid, ])
  depth <- depth[valid, ]
  stopifnot(min(depth)>0L,all(counts$mc+counts$hmc <= counts$total),
            all(counts$total <= depth),all(diff(position)>0L))
  list(reference = position,pos = position[valid],counts = counts,depth = depth)
}

# The 04a mask stores base zero in the high bit of byte one. A measured
# CG is fully visible only when both the C and the G were present.
read_visibility <- function(chr) readRDS(file.path("04_reference/masks",paste0(chr,".rds")))
visible_base <- function(mask, pos) {
  stopifnot(all(pos>=0 & pos<mask$length))
  byte <- as.integer(mask$packed[pos %/% 8L + 1L])
  bitwAnd(byte, bitwShiftL(1L,7L - pos %% 8L)) != 0L
}
visible_dyads <- function(mask, pos) visible_base(mask,pos) & visible_base(mask,pos+1L)
# Count visible bases preceding each boundary without allocating a logical
# vector the length of the entire chromosome.
visibility_counts <- function(mask, start, end) {
  bits <- t(vapply(0:255,function(byte) as.integer(intToBits(byte)[8:1]),integer(8)))
  partial <- cbind(0L,t(apply(bits,1L,cumsum)))
  packed <- as.integer(mask$packed) + 1L
  totals <- c(0L,cumsum(partial[packed,9]))
  preceding <- function(boundary) {
    whole <- boundary %/% 8L
    index <- packed[pmin(length(packed),whole + 1L)]
    totals[whole+1L] + partial[cbind(index, boundary %% 8L + 1L)]
  }
  preceding(end) - preceding(start)
}
