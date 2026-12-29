# Rscript verification/core/donors.R
source("verification/core/compare.R")
old <- "../investigations/cohorts/results"
a <- "01_measurements/tables"
b <- "02_chromatin_signals/tables"
# Text rounding of mass/volume fractions is below 1e-14. Per-base sums
# of nonnegative BigWig floats can differ at the last few double digits,
# so allow 1e-12 absolute plus 1e-13 relative, including the resulting ratios.
cohort <- function(file, keys, fields = character(), atol = 0, rtol = 0, folder = a) {
  name <- paste0(file, ".tsv")
  compare_tables(file.path(folder, name), file.path(old, name), file, keys, fields, atol, rtol)
}
records <- read_tsv(file.path(a, "records.tsv"))
all_ids <- rbind(read_tsv(file.path(old, "files.tsv")), read_tsv(file.path(old, "early_files.tsv")))
digests <- rbind(all_ids[c("file_id", "sha256")],
 data.frame(file_id = c("F0BDTQCUE2V", "lineup.png"),
   sha256 = c("527e9aaeff5af9664e19350278a67d4e8c5236718ee2a54bebfd498e42115373",
              "53c0f2bb7ee01069766434f723949f78584569ecb0272e4c21034fe951e15cc6")))
markers <- names(read_tsv(file.path(old, "k36_markers.tsv")))[8:18]
checks <- rbind(
  compare_tables(records[records$file_id %in% digests$file_id, ], digests, "record_hashes", "file_id"),
  cohort("P12_evoC", "mouse_label"),
  cohort("adult_evoC", "tag", "nominal_fraction", 1e-14),
  cohort("deep_EM_evoC", "tag"),
  cohort("k36_to_pools", "track", folder = b),
  cohort("K36_age_intervals", "track", folder = b),
  cohort("marker_coordinates", "marker", folder = b),
  cohort("k36_markers", "track", markers, 1e-12, 1e-13, b))
save_comparison(checks, "verification/core/donors.tsv")
