# Rscript verification/external/check_41ab.R
# Match sample evidence, archive digests, workbook rows and reciprocal positions.
source("verification/core/compare.R")
tables <- "41_development/tables"
original <- "../investigations/development/results"
retained <- file.path(Sys.getenv("BAP1_WORK", "/data2/codex/work"), "retained/development")
data.table::setDTthreads(2L)
evidence <- list()
for (name in c("GSE60731_samples","GSE166423_samples","GSE212441_samples","minto_workbooks","purkinje_files")) {
  file <- paste0(name, ".tsv")
  evidence[[name]] <- compare_tables(file.path(tables, file), file.path(original, file), name,
                                    if (name == "purkinje_files") "file" else NULL)
}
inv <- read_tsv(file.path(tables, "inventory.tsv"))
for (archive in unique(inv$archive)) {
  ref <- file.path(original, paste0(sub("[.]tar.*", "", archive), "_inventory.tsv"))
  evidence[[archive]] <- compare_tables(inv[inv$archive == archive, ], ref, archive)
}
# Only extracted bigWigs remain. Their original tar digest is untested.
bg <- read_tsv(file.path(original, "GSE166423_OxBS-Seq_BS-Seq_bigWigs_inventory.tsv"))
pc <- read_tsv(file.path(tables, "purkinje_files.tsv"))
stopifnot(setequal(bg$member, pc$file[endsWith(pc$file, ".bw")]),
          all(bg$size == pc$bytes[match(bg$member, pc$file)]))
hashes <- read_tsv(file.path(tables, "archives.tsv"))
logged <- c(readLines("../logs/get_geo.log"), readLines("../logs/geo_sample_metadata.log"))
print(hashes)
stopifnot(all(hashes$sha256[!endsWith(hashes$file, ".chain")] %in% sub(".* ", "", logged)))
for (path in Sys.glob(file.path(retained, "minto_*.tsv.gz"))) {
  tag <- sub("[.]tsv.gz", "", basename(path))
  x <- readRDS(file.path(tables, paste0(tag, ".rds")))
  # Source TSV uses NA for both literal NA and blank workbook cells.
  x[] <- lapply(x, function(v) {if (is.character(v)) v[v == "NA"] <- NA_character_; v})
  y <- data.table::fread(path, check.names = FALSE, sep = "\t", strip.white = FALSE, na.strings = "NA",
                          data.table = FALSE, integer64 = "double")
  # readxl and openpyxl decode decimal Excel numbers independently.
  # Allow 10 binary64 epsilons relative, with no absolute floor.
  floating <- names(x)[vapply(x,is.double,TRUE)]
  evidence[[tag]] <- compare_tables(x, y, tag, numeric_fields = floating, rtol = 10 * .Machine$double.eps)
}
evidence$mm9 <- compare_tables(readRDS(file.path(tables, "mm9_coordinates.rds")),
                               file.path(original, "mm9_coordinates.tsv.gz"), "lab_to_mm9")
save_comparison(do.call(rbind,evidence), "verification/external/41ab.tsv")
