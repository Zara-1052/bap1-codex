# 42_lineage/section_42a_atlas_counts.R
# Which normal cells and libraries define each reference state?
# Unit: a cell in the two annotation tables, then one peak by source library
# and cell type in the aggregated matrix.
# Inputs: Sarropoulos cell and CRE tables, optional public SummarizedExperiment,
# or retained work/retained/lineage/counts.i4 if the single-cell matrix is absent.
# Outputs: 42_lineage/tables/{samples.tsv,samples.rds,counts.rds,reference_sources.tsv}
# Working directory: research/R
# Rscript 42_lineage/section_42a_atlas_counts.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
work <- Sys.getenv("BAP1_WORK", "/data2/codex/work")
source_dir <- file.path(work, "downloads/lineage")
counts_path <- file.path(work, "retained/lineage/counts.i4")
prefix <- "Mouse_Cereb_ATAC_"
paths <- file.path(source_dir, paste0(prefix, c("Cell_info.txt","CRE_info.txt","CREs_SE.rds")))
tables <- "42_lineage/tables"
dir.create(tables, showWarnings = FALSE, recursive = TRUE)
data.table::setDTthreads(2)
sha <- function(p) if (file.exists(p)) digest::digest(file = p, algo = "sha256", serialize = FALSE) else NA_character_
sources <- data.frame(file = basename(paths), source = paste0("https://apps.kaessmannlab.org/mouse_cereb_atac/",
                      basename(paths)), size = file.size(paths), sha256 = vapply(paths, sha, ""))
print(sources)
write_precise(sources, file.path(tables, "reference_sources.tsv"))

# 1. The same library can supply several cell types. The groups are kept
# even when small so that all peak counts remain accounted for.
cells <- data.table::fread(paths[1], na.strings = "NA", data.table = FALSE)
peaks <- data.table::fread(paths[2], na.strings = "NA", select = "peak", data.table = FALSE)
stopifnot(!anyDuplicated(cells$Cell), !anyDuplicated(peaks$peak))
key <- paste(cells$Lib, cells$Cell_type, sep = ":")
groups <- sort(unique(key))
# The integers have no embedded labels. Read the corresponding column
# names in file order, even on systems with a different collation locale.
if (!file.exists(paths[3])) {
  labels <- read.delim(file.path(dirname(counts_path), "samples.tsv"), quote = "")
  stopifnot(!anyDuplicated(labels$key_id), setequal(groups, labels$key_id))
  groups <- labels$key_id
}
samples <- cells %>% group_by(Lib, Cell_type, Cell_type_description, Dev_stage, Sex) %>%
  summarise(n = n(), depth = sum(nFrags), TSS = mean(TSSEnrichment),
            average_pseudotime = mean(Pseudotime_GC), .groups = "drop") %>%
  mutate(key_id = paste(Lib, Cell_type, sep = ":"))
stopifnot(!anyDuplicated(samples$key_id), setequal(samples$key_id, groups), sum(samples$n) == nrow(cells))
samples <- samples[match(groups, samples$key_id), ]
cat(nrow(cells), "cells in", nrow(samples), "cell type by library groups\n")
print(samples %>% filter(Dev_stage == "P14", grepl("^GC_", Cell_type)))

# 2. Rebuild the peak-by-group matrix if the original object is available.
# Values can exceed one. Binarizing would change both the numerator and
# normalization denominator. Every input column contributes exactly once.
if (file.exists(paths[3])) {
  atlas <- readRDS(paths[3])
  signal <- SummarizedExperiment::assay(atlas, 1L)
  stopifnot(inherits(signal, "sparseMatrix"), identical(rownames(signal), peaks$peak),
            identical(colnames(signal), cells$Cell), all(is.finite(signal@x)), min(signal@x) >= 0)
  cat(length(signal@x), "nonzero entries with range", range(signal@x), "\n")
  design <- Matrix::sparseMatrix(i = seq_along(key), j = match(key, groups), x = 1,
                                 dims = c(length(key), length(groups)))
  counts <- as.matrix(signal %*% design)
  total_by_group <- tapply(Matrix::colSums(signal), factor(key, levels = groups), sum)
  stopifnot(all(colSums(counts) == total_by_group), all(rowSums(counts) == Matrix::rowSums(signal)),
            all(counts == round(counts)), max(counts) <= .Machine$integer.max)
  set.seed(86334)
  for (j in sample(seq_along(groups), 25L)) {
    rows <- sample.int(nrow(signal), 200L)
    direct <- Matrix::rowSums(signal[rows, key == groups[j], drop = FALSE])
    stopifnot(all(counts[rows, j] == direct))
  }
  storage.mode(counts) <- "integer"
  cat("Reaggregated single cells and checked 5,000 direct sums\n")
} else {
  # This branch can check all group labels, margins and downstream summaries.
  # Individual barcode-to-peak assignments cannot be tested from these counts.
  n_values <- nrow(peaks) * nrow(samples)
  stopifnot(file.size(counts_path) == 4 * n_values)
  counts <- matrix(readBin(counts_path, integer(), n = n_values, size = 4L, endian = "little"),
                   nrow = nrow(peaks), ncol = nrow(samples))
  cat("Supplied group counts, sha256", sha(counts_path), "\n")
}
dimnames(counts) <- list(peaks$peak, groups)
stopifnot(!anyNA(counts), min(counts) >= 0)
samples$access_counts <- colSums(counts)
print(counts[1:4, 1:3])
print(quantile(samples$access_counts))
if (!file.exists(paths[3])) stopifnot(all(samples$access_counts == labels$access_counts))
# Keep the original 15-digit TSV companion and full precision for profiling.
data.table::fwrite(samples, file.path(tables, "samples.tsv"), sep = "\t", na = "NA", quote = FALSE)
saveRDS(samples, file.path(tables,"samples.rds"))
saveRDS(counts, file.path(tables, "counts.rds"))
cat("Peak counts and metadata saved in", tables, "\n")
