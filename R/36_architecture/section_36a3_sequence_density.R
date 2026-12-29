# 36_architecture/section_36a3_sequence_density.R
# What does one unit of the deposited partner score count in mm10?
# Unit  one megabase, counting starts of valid adjacent nucleotide pairs
# Inputs  36a1 grid and indexed mm10.fa
# Outputs  36_architecture/tables/sequence_density.tsv
# Working directory  research/R. Rscript 36_architecture/section_36a3_sequence_density.R

suppressPackageStartupMessages({ library(data.table); library(Rsamtools); library(Biostrings) })
source("shared/precision.R")
setDTthreads(1L)
out <- "36_architecture/tables"
path <- file.path(Sys.getenv("WORKROOT", "/data2/codex/work"), "reference_data/mm10.fa")
stopifnot(file.exists(paste0(path, ".fai")))
fasta <- FaFile(path)
grid <- readRDS(file.path(out, "grid.rds"))

# 36a3.1  Count the dinucleotide starting at each base of the window --------
# Include one extra base on the right so a CG starting at the final base
# is counted here. Dinucleotides containing ambiguous bases drop out of
# both sums. Count uppercase and soft-masked bases identically.
measure_density <- function(rows) {
    left <- pmax(0L, rows$start)
    right <- pmin(rows$bases, rows$end + 1L)
    sequence <- scanFa(fasta, GRanges(rows$chrom, IRanges(left + 1L, right)))
    counts <- dinucleotideFrequency(sequence, step = 1L)
    data.table(idx = rows$idx, cpg_pairs = counts[, "CG"], valid_pairs = rowSums(counts))
}
measurements <- rbindlist(lapply(unique(grid$chrom), function(ch) {
    cat("Counting adjacent pairs on", ch, "\n")
    measure_density(grid[chrom == ch])
}))
density <- measurements[grid, on = "idx"]
density[, unrounded := ifelse(valid_pairs > 0, cpg_pairs / valid_pairs, NA_real_)]
density[, complete := start >= 0 & end < bases]

# 36a3.2  Show both the reconstructed and deposited sequence measurements -
# The original atlas supplies six significant digits for only some windows.
# Keep the supplied values in the contact analysis, including its gaps.
density[, six_digits := as.numeric(sprintf("%.6g", unrounded))]
density[, same_printed := is.finite(cpg) & sprintf("%.6g", cpg) == sprintf("%.6g", unrounded)]
print(density[, .(windows = .N, with_sequence = sum(valid_pairs > 0), supplied = sum(is.finite(cpg)),
                  agreement = sum(same_printed)), by = complete])
print(head(density[is.finite(cpg) & !same_printed]))
write_precise(density, file.path(out, "sequence_density.tsv"))
cat("Saved nucleotide denominators in", out, "\n")
