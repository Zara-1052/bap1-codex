# 38_gene_contacts/sites.R
# Shared measurements for 38 and the study of discordant changes. Return
# one chromosome at a time so coverage and the raw counts can be inspected.
source("shared/measurements.R")
suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
autosomes <- paste0("chr", 1:19)
fields <- unlist(lapply(c("M", "H", "T"), paste0, 0:15))
gene_table_dir <- "38_gene_contacts/tables"

# M, H and T count methylated, hydroxymethylated and all modified molecules.
# Some modified calls are untyped, so the depth is T + unmodified C.
# Require an available BigWig value for each mark and positive count depth
# across every pool. ref indexes *all* CpGs, pos only the common CpGs.
common_calls <- function(chrom) {
    site <- read_sites(chrom)
    early <- read_counts("P12", chrom)
    adult <- read_counts("adult", chrom)
    ids <- c(dimnames(early)[[2]], dimnames(adult)[[2]])
    marks <- c("num_mC", "num_hmC", "num_modC", "num_C", "num_total")
    stopifnot(identical(ids, dimnames(site$milli)[[2]]),
              identical(dimnames(early)[[3]], marks), identical(dimnames(adult)[[3]], marks),
              nrow(early) == length(site$pos), nrow(adult) == length(site$pos))
    depth <- cbind(early[, , 3] + early[, , 4], adult[, , 3] + adult[, , 4])
    common <- site$common & rowSums(depth > 0L) == length(ids)
    counts <- array(0L, c(sum(common), 16L, 4L), list(NULL, ids, c("M", "H", "T", "C")))
    counts[, 1:8, ] <- early[common, , 1:4]
    counts[, 9:16, ] <- adult[common, , 1:4]
    depth <- depth[common, , drop = FALSE]
    stopifnot(all(counts >= 0L), all(counts[, , "M"] + counts[, , "H"] <= counts[, , "T"]))
    list(ref = site$pos, pos = site$pos[common], counts = counts, depth = depth)
}
read_genic <- function(chrom) readRDS(file.path(gene_table_dir, "genic", paste0(chrom, ".rds")))

# Test point membership in the union of intervals from a *single* chromosome.
# A site on an exclusive end is already outside that interval.
in_intervals <- function(position, intervals) {
    findInterval(position, sort(intervals$start)) > findInterval(position, sort(intervals$end))
}
