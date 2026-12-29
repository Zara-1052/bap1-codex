# 32_promoters/contact_intervals.R
# BED intervals in mm10 on the same coordinate convention as the Coolers.
source("shared/intervals.R")
autosomes <- paste0("chr", 1:19)
bed_keys <- c("chrom", "start", "end")
read_contact_bed <- function(path) {
    rows <- fread(path, header = FALSE, sep = "\t", select = 1:3, col.names = bed_keys)
    bad <- rows[is.na(start) | is.na(end) | end <= start]
    if (nrow(bad)) { print(bad[1L]); stop("Invalid interval in ", path) }
    rows
}
# Merge overlapping or touching records, without counting repeated bases.
union_bed <- function(x) {
    r <- GenomicRanges::reduce(as_bed_ranges(x), with.revmap = TRUE)
    data.table(chrom = as.character(GenomicRanges::seqnames(r)), start = IRanges::start(r) - 1L,
               end = IRanges::end(r), n_intervals = lengths(r$revmap))[order(chrom, start)]
}
contact_mask <- function(mariner) {
    inputs <- file.path(mariner, "tads", c("250123blacklist.bed", "mm10-blacklist.v2.bed", "cre_artifact_blacklist.bed"))
    union_bed(rbindlist(lapply(inputs, read_contact_bed)))
}
contact_counts <- function(q, r) GenomicRanges::countOverlaps(as_bed_ranges(q), as_bed_ranges(r), ignore.strand = TRUE)
coverage_bp <- function(q, r) {
    covered <- union_bed(r)
    pairs <- GenomicRanges::findOverlaps(as_bed_ranges(q), as_bed_ranges(covered), ignore.strand = TRUE)
    i <- S4Vectors::queryHits(pairs)
    j <- S4Vectors::subjectHits(pairs)
    bp <- pmin(q$end[i], covered$end[j]) - pmax(q$start[i], covered$start[j])
    amount <- rowsum(bp, i, reorder = FALSE)
    total <- integer(nrow(q))
    total[as.integer(rownames(amount))] <- amount[, 1]
    stopifnot(all(total <= q$end - q$start))
    total
}
# The two original HOMER files are byte-identical to the copies read
# in 31b. Reuse those per-library values and mask only in this chapter.
homer_samples <- function(age) {
    x <- readRDS(file.path("31_panels/tables", paste0(age, "_compartments.rds")))
    x[, .(chrom, start, end, ctrl_M1, ctrl_M2, ctrl_M3, mut_M1, mut_M2, mut_M3, ctrl, mut, change)]
}
