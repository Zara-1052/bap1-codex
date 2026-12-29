# shared/external_sites.R
# The center is a zero-based base. With radius r the width is 2*r + 1.
source("shared/intervals.R")
around_center <- function(sites, radius) {
  data.frame(chrom = sites$chrom, start = sites$center - radius, end = sites$center + radius + 1L)
}
distance_to_tss <- function(sites, genes) {
  # Compare both flanking start bases. A start at the center has distance 0.
  distance <- rep(NA_real_, nrow(sites))
  for (chr in unique(sites$chrom)) {
    starts <- sort(genes$tss[genes$chrom == chr])
    if (!length(starts)) stop("No annotated starts for ", chr)
    idx <- which(sites$chrom == chr)
    center <- sites$center[idx]
    k <- findInterval(center, starts)
    distance[idx] <- pmin(abs(center - starts[pmax(1L, k)]),
                          abs(center - starts[pmin(length(starts), k + 1L)]))
  }
  distance
}
# These four intervals and the two chapter 03 tables use mm10 throughout.
external_landmarks <- function(mariner, regions = "03_regions/tables") {
  read_bed <- function(name) {
    data.table::fread(file.path(mariner, name), header = FALSE, select = 1:3,
                       col.names = c("chrom","start","end"), data.table = FALSE)
  }
  list(cre = read_bed("tads/cre_artifact_blacklist.bed"),
       artifact = read_bed("abc/reference/mm10_merged_blacklist.bed"),
       ctcf = read_bed("peaks/CTCF.bed"), motif = read_bed("peaks/ctcf_motifs_mm10.bed"),
       cgi = data.table::fread(file.path(regions,"islands.tsv.gz"), data.table = FALSE),
       all_genes = data.table::fread(file.path(regions,"all_genes.tsv.gz"), data.table = FALSE))
}
artifact_overlap <- function(windows, landmarks) {
  cre <- overlaps_bed(windows, landmarks$cre)
  artifact <- overlaps_bed(windows, landmarks$artifact)
  data.frame(cre, artifact, clean = !cre & !artifact)
}
