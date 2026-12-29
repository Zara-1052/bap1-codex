# Rscript verification/core/region_precision.R
# The primary 03a comparison retains its strict relative bound. Locate the
# discrepancy by decoding the original input a second way. No changes to
# the R analysis or reference table are made by this check.
source("verification/core/compare.R")
source("shared/formats.R")
pd <- reticulate::import("pandas", convert = FALSE)
sources <- read_tsv("03_regions/tables/region_sources.tsv")
paths <- grep("diffbind_results", sources$path, value = TRUE)
names(paths) <- c("ub", "atac", "me3", "ac", "ring")
stopifnot(length(paths) == 5L, grepl("K119ub", paths[1]), grepl("ATAC", paths[2]),
          grepl("K27me3", paths[3]), grepl("K27ac", paths[4]), grepl("Ring1B", paths[5]))
records <- list()
for (name in names(paths)) {
  file <- paste0(name, ".tsv.gz")
  raw <- read_tsv(paths[name])
  # Parsing only. Preserve every original row and perform all selections
  # by the one-based source row in R. The original used pandas' default
  # decimal parser. Its round-trip parser is an independent control.
  legacy <- reticulate::py_to_r(pd$read_csv(unname(paths[name]), sep = "\t"))
  precise <- reticulate::py_to_r(pd$read_csv(unname(paths[name]), sep = "\t", float_precision = "round_trip"))
  current <- read_tsv(file.path("03_regions/tables", file))
  frozen <- read_tsv(file.path("../results/core", file))
  rows <- current$source_row
  stopifnot(identical(rows, frozen$source_row), identical(current$chrom, raw$Peak_Chr[rows]),
            all(current$start == raw$Peak_Start[rows] - 1L), all(current$end == raw$Peak_End[rows]))
  for (field in c("Fold", "FDR", "Conc", "Conc_ctrl", "Conc_mut")) {
    now <- current[[field]]
    old <- frozen[[field]]
    a <- precise[[field]][rows]
    b <- legacy[[field]][rows]
    # Hold the same relative tolerance, including exact zero.
    failures <- function(x, y) sum(abs(x - y) > 8e-15 * abs(y))
    at <- which.max(abs(now - old))
    records[[paste(name, field)]] <- data.frame(panel = name, field, n = length(now),
      fail_original = failures(now, old), fail_round_trip = failures(now, a),
      fail_legacy = failures(b, old), fail_direct = failures(now, raw[[field]][rows]),
      max_gap = max(abs(now - old)), source_row = rows[at], r_value = now[at], archived = old[at],
      changed_sign = sum(sign(now) != sign(old)), changed_FDR_05 = if (field == "FDR") sum((now < .05) != (old < .05)) else 0,
      rank_changes = sum(rank(now) != rank(old)))
  }
  # Carry the historical representation as a separate table for exact
  # downstream checks, holding every coordinate and assignment fixed.
  historical <- current
  for (field in c("Fold", "FDR", "Conc", "Conc_ctrl", "Conc_mut")) historical[[field]] <- legacy[[field]][rows]
  saveRDS(historical, file.path("verification/core", paste0("archived_decimal_", name, ".rds")))
}
comparison <- do.call(rbind, records)
print(comparison)
data.table::fwrite(comparison, "verification/core/region_precision.tsv", sep = "\t")
stopifnot(all(comparison$fail_direct == 0), all(comparison$fail_round_trip == 0),
          all(comparison$fail_legacy == 0))
