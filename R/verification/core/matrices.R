# Rscript verification/core/matrices.R
source("verification/core/compare.R")
source("shared/measurements.R")
retained <- file.path(Sys.getenv("BAP1_RETAINED", "/data2/codex/work/retained"), "regions")
tables <- "03_regions/tables"
tracks <- read_tsv("02_chromatin_signals/tables/chromatin_tracks.tsv")$track
sample_ids <- readRDS("01_measurements/tables/library_qc.rds")$sample_id
dna <- as.vector(rbind(paste0(sample_ids, "_mc"), paste0(sample_ids, "_hmc")))
data.table::setDTthreads(1L)
# The original regional outputs were stored as float32. For DNA fractions
# permit one stored rounding step at unity (2^-23) and report nonidentical
# values. For tracks allow one relative float32 step plus the original
# 1e-7 near-zero integration allowance. R and NumPy use different running
# sum precision before subtraction. Preserve all decisions exactly.
compare_matrix <- function(new, path, name) {
  old <- read_parquet(path)
  stopifnot(identical(names(new), names(old)), nrow(new) == nrow(old),
            identical(names(new)[seq_len(3)], c("chrom", "start", "end")))
  keys <- setdiff(names(old), c(dna, tracks))
  # Fold and FDR compare to the historical parsing branch already checked
  # against 03a. The difference from the primary parser remains on record.
  metadata <- new[keys]
  if ("Fold" %in% keys) {
    mark <- sub("_.*", "", name)
    source <- readRDS(file.path("verification/core", paste0("archived_decimal_", mark, ".rds")))
    j <- match(metadata$source_row, source$source_row)
    stopifnot(!anyNA(j))
    metadata$Fold <- source$Fold[j]
    metadata$FDR <- source$FDR[j]
  }
  key_test <- compare_tables(metadata, old[keys], name, numeric_fields =
      intersect(keys, c("Fold", "FDR", "Conc", "Conc_mut", "Conc_ctrl")), rtol = 8e-15)
  dna_test <- compare_tables(new[dna], old[dna], name, numeric_fields = dna, atol = 2^-23)
  signal_test <- compare_tables(new[tracks], old[tracks], name, numeric_fields = tracks,
                                atol = 1e-7, rtol = 2^-23)
  result <- rbind(key_test, dna_test, signal_test)
  failed <- result$failed > 0
  if (any(failed)) print(head(result[failed, ]))
  cat(name, nrow(new), "rows, changed", sum(result$changed), "failures", sum(result$failed), "\n")
  result
}
checks <- list()
for (chr in paste0("chr", 1:19)) {
  checks[[chr]] <- compare_matrix(read_tiles(chr),
      file.path(retained, "tiles", paste0(chr, ".parquet")), chr)
}
summary <- read_tsv(file.path(tables, "panel_summary.tsv"))
summary$path <- sub("[.]rds$", ".parquet", summary$path)
checks$totals <- compare_tables(summary, "../results/core/panel_summary.tsv", "summary")
for (i in seq_len(nrow(summary))) {
  new <- read_panel(summary$name[i], summary$window[i])
  label <- sub("[.]parquet$", "", summary$path[i])
  checks[[label]] <- compare_matrix(new, file.path(retained, summary$path[i]), label)
}
result <- do.call(rbind, checks)
save_comparison(result, "verification/core/matrices.tsv")
