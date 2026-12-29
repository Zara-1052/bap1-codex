# Rscript verification/contacts/check_93b1_sites.R
# Independent assignment by IRanges on the archived integer counts.
source("verification/contacts/compare.R")
source("shared/formats.R")
v <- "verification/contacts"
retained <- "/data2/codex/work/retained"
study <- "../investigations"
acquisition <- fread(file.path(study, "acquisition/results/libraries.tsv"))
summits <- fread(file.path(study, "polycomb/results/methyl_keys_main.tsv"))
parts <- fread(file.path(study, "polycomb/results/me1_blocks_parts.tsv.gz"))
checks <- list()
checks$offsets <- check_columns(fread("45_acquisition/tables/libraries.tsv"), acquisition,
                                "sample offsets", "sample_id")
checks$windows <- check_columns(fread("29_polycomb/tables/methyl/connected/methyl_keys_main.tsv"),
  summits, "window geometry", "landmark", fields = c("chrom", "start", "end", "center"))
checks$pieces <- check_columns(fread("29_coding/tables/me1_blocks_parts.tsv.gz"),
  parts, "retained block pieces", c("chrom", "start", "end", "id", "block"))

# The genome release and the common count release may differ. Recalculate
# classification support from raw fields, ignoring the BigWig support mask.
common_positions <- function(chr) {
  pos <- read_npz(file.path(retained, "cg", paste0(chr, ".npz")), "pos")$pos
  keep <- rep(TRUE, length(pos))
  for (age in c("adult", "P12")) {
    raw <- read_npz(file.path(retained, "quant", age, paste0(chr, ".npz")), c("fields", "sample_id", "raw"))
    stopifnot(setequal(raw$sample_id, acquisition[stage == age, sample_id]),
              all(raw$fields[3:4] == c("num_modC", "num_C")), dim(raw$raw)[1] == length(pos))
    for (j in seq_along(raw$sample_id))
      keep <- keep & ((raw$raw[, j, 3] > 0) | (raw$raw[, j, 4] > 0))
  }
  pos[keep]
}
all_hits <- function(query, positions, fields, shift = 0L) {
  intervals <- IRanges::IRanges(start = query$start + 1L, end = query$end)
  points <- IRanges::IRanges(start = positions + 1L + shift, width = 1L)
  ov <- IRanges::findOverlaps(intervals, points)
  unique(cbind(query[S4Vectors::queryHits(ov), ..fields],
               position = positions[S4Vectors::subjectHits(ov)]))
}

windows <- blocks <- shifted <- list()
for (chr in paste0("chr", 1:19)) {
  pos <- common_positions(chr)
  k <- summits[chrom == chr]
  windows[[chr]] <- all_hits(k, pos, c("landmark", "chrom"))
  if (chr %in% c("chr18", "chr19")) {
    shifted[[chr]] <- all_hits(k, pos, c("landmark", "chrom"), -1L)
    blocks[[chr]] <- all_hits(parts[chrom == chr], pos, c("id", "block", "chrom"))
  }
  cat(chr, length(pos), "common sites and", nrow(windows[[chr]]), "overlaps\n")
}
write_precise(rbindlist(windows), file.path(v, "93b1_window_ids.tsv.gz"))
write_precise(rbindlist(blocks), file.path(v, "93b1_block_ids.tsv.gz"))
write_precise(rbindlist(shifted), file.path(v, "93b1_shifted_ids.tsv.gz"))
write_comparisons(checks, "93b1_inputs.tsv")
