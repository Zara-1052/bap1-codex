# Rscript verification/external/check_42abc.R
# Sample group means can differ by order of addition and 15-digit serialization.
# Allow 2e-13 relative for up to several thousand additions. Site coordinates
# and decisions are exact. The historical CRE table was printed at 9 digits.
source("verification/core/compare.R")
source("shared/formats.R")
tables <- "42_lineage/tables"
original <- "../investigations/lineage/results"
retained <- file.path(Sys.getenv("BAP1_WORK", "/data2/codex/work"), "retained/lineage")
data.table::setDTthreads(2L)
left <- function(name) read_tsv(file.path(tables,name))
right <- function(name) read_tsv(file.path(original,name))
src <- left("reference_sources.tsv")
ref <- right("reference_sources.tsv")
ev <- list(files = compare_tables(src[!is.na(src$size), ],ref[ref$file %in% src$file[!is.na(src$size)], ],"public_sources"))
meta <- left("samples.tsv")
old <- read_tsv(file.path(retained,"samples.tsv"))
stats <- c("TSS","average_pseudotime")
ev$sample <- compare_tables(meta, old, "count_matrix_labels",numeric_fields = stats,rtol = 2e-13)
ev$profiles <- compare_tables(meta, right("source_libraries.tsv"), "source_libraries",numeric_fields = stats,rtol = 2e-13)
counts <- readRDS(file.path(tables,"counts.rds"))
stopifnot(identical(colnames(counts),old$key_id))
con <- file(file.path(retained,"counts.i4"), "rb")
for (j in seq_len(ncol(counts))) {
  source_col <- readBin(con, integer(), n = nrow(counts), size = 4L, endian = "little")
  stopifnot(identical(unname(counts[,j]),source_col))
}
close(con)
cat("Supplied group counts checked in order", length(counts), "integers\n")
sites <- readRDS(file.path(tables,"anchors.rds"))
numeric <- c("ref_fdr","ref_log2FC","phastCons")
ev$sites <- compare_tables(sites,right("cre_coordinates.tsv.gz"),"cre_coordinates",numeric_fields = numeric,rtol=5.01e-9)
ev$anchors <- compare_tables(sites, read_parquet(file.path(Sys.getenv("BAP1_LINEAGE_REF"),"anchors.parquet")), "atlas_anchors",
                             numeric_fields = numeric,rtol=5.01e-9)
for (file in c("distance_check.tsv.gz","distance_check_counts.tsv"))
  ev[[file]] <- compare_tables(left(file),right(file),file)
ev$cpm <- compare_tables(readRDS(file.path(tables,"gc_cpm.rds")), read_parquet(file.path(retained,"gc_cpm.parquet")),
                         "gc_cpm")
ev$activity <- compare_tables(left("external_activity.tsv.gz"),right("external_activity.tsv.gz"),
                              "marker_activity", c("key_id","tag"), c(stats,"cpm_per_locus"),rtol=2e-13)
matrix <- left("external_marker_matrix.tsv")
ev$display <- compare_tables(matrix,right("external_marker_matrix.tsv"),"heatmap_CPM",
                              numeric_fields = names(matrix)[-1],rtol = 5e-15)
save_comparison(do.call(rbind,ev),"verification/external/42abc_rebuilt.tsv")
