# 07_regional_counts/section_07a_depth_and_position.R
# Which coverage rule and coordinate convention produced the P12 gene release?
# Unit: one candidate convention applied to all P12 chr19 gene intervals.
# Inputs: sections 01b/c site and count arrays, 06a historical gene rows.
# Outputs: 07_regional_counts/tables/P12_chr19_schema.tsv and worked_example.tsv
# Working directory: research/R
# Rscript 07_regional_counts/section_07a_depth_and_position.R

source("shared/measurements.R")
tables <- "07_regional_counts/tables"
dir.create(tables, recursive = TRUE, showWarnings = FALSE)
chr <- "chr19"
release <- data.table::fread("06_reported_regions/historical/P12_genes.tsv.gz", data.table = FALSE)
regions <- release[release$chrom == chr, ]
pos <- read_sites(chr)$pos
raw <- read_counts("P12", chr)
cytosines <- raw[, , "num_modC"] + raw[, , "num_C"]
all_reads <- raw[, , "num_total"]
sample_ids <- colnames(cytosines)
stopifnot(all(grepl("ctrl", sample_ids[1:4])), all(grepl("mut", sample_ids[5:8])))
cat(nrow(regions), "gene records,", length(pos), "CpGs,", ncol(cytosines), "pools\n")

# 1. Inspect the positions a single gene would contribute. One zero depth
# does not disqualify a position when the mean is at least ten.
example <- regions[1, ]
inside <- pos >= example$start & pos < example$end
example_sites <- data.frame(chrom = chr, gene = example$name, pos = pos[inside],
    mean_depth = rowMeans(cytosines[inside, ]), minimum = matrixStats::rowMins(cytosines[inside, ]),
    mean_all = rowMeans(all_reads[inside, ]), cytosines[inside, ], check.names = FALSE)
print(head(example_sites[, 1:7]))
data.table::fwrite(example_sites, file.path(tables, "worked_example.tsv"), sep = "\t")

# 2. Four depth thresholds use either cytosines or all reads to select
# sites. Fractions always use the typed and untyped cytosine denominator.
# Precompute cumulative counts once per selection to try five boundaries.
prefix_counts <- function(x, keep) {
  rbind(0, apply(x[keep, , drop = FALSE], 2, function(y) cumsum(as.numeric(y))))
}
regional_sum <- function(prefix, bounds) {
  prefix[bounds$right + 1L, , drop = FALSE] - prefix[bounds$left + 1L, , drop = FALSE]
}
rules <- data.frame(offset = c(0L, 0L, 1L, 1L, -1L), closed_end = c(FALSE, TRUE, FALSE, TRUE, FALSE))
results <- list()
for (depth in c("cytosine", "all")) {
  d <- if (depth == "cytosine") cytosines else all_reads
  selection <- list(mean10 = rowMeans(d) >= 10, mean_gt10 = rowMeans(d) > 10,
                    any10 = matrixStats::rowMaxs(d) >= 10, all10 = matrixStats::rowMins(d) >= 10)
  for (threshold in names(selection)) {
    keep <- selection[[threshold]]
    total <- prefix_counts(cytosines, keep)
    m <- prefix_counts(raw[, , "num_mC"], keep)
    h <- prefix_counts(raw[, , "num_hmC"], keep)
    for (j in seq_len(nrow(rules))) {
      # On an integer grid a closed right edge at b is [a,b+1).
      b <- site_bounds(pos[keep] + rules$offset[j], regions$start, regions$end + rules$closed_end[j])
      den <- regional_sum(total, b)
      mean_coverage <- rowMeans(den) / b$n
      contrast <- function(prefix) {
        rate <- regional_sum(prefix, b) / den
        rowMeans(rate[, 5:8]) - rowMeans(rate[, 1:4])
      }
      m_error <- abs(contrast(m) - regions$mc_delta)
      h_error <- abs(contrast(h) - regions$hmc_delta)
      results[[length(results) + 1L]] <- data.frame(stage = "P12", chrom = chr, threshold, depth,
        offset = rules$offset[j], closed_end = rules$closed_end[j], n = nrow(regions),
        same_n = sum(b$n == regions$num_contexts),
        same_coverage = sum(abs(mean_coverage - regions$mean_coverage) <=
                            1e-8 * (1 + abs(regions$mean_coverage)), na.rm = TRUE),
        same_mc = sum(m_error < 1e-8, na.rm = TRUE), median_error_mc = median(m_error, na.rm = TRUE),
        same_hmc = sum(h_error < 1e-8, na.rm = TRUE), median_error_hmc = median(h_error, na.rm = TRUE))
    }
  }
}
schema <- do.call(rbind, results)
winners <- subset(schema, same_n == n & same_coverage == n & same_mc == n & same_hmc == n)
print(winners)
data.table::fwrite(schema, file.path(tables, "P12_chr19_schema.tsv"), sep = "\t")
cat("Saved", nrow(schema), "candidate conventions in", tables, "\n")
