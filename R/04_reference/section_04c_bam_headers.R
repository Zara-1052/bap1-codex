# 04_reference/section_04c_bam_headers.R
# Which available libraries were mapped against the masked reference?
# Unit: a BAM path as recorded by a source table or the laboratory directory.
# Inputs: experiment BAM keys, sample sheets, indexed BAM headers.
# Output: 04_reference/tables/alignment_sources.tsv
# Working directory: research/R
# Rscript 04_reference/section_04c_bam_headers.R

source("shared/formats.R")
suppressPackageStartupMessages(library(dplyr))
lab <- Sys.getenv("LAB_2", "/data2/rs_256")
expected <- Sys.getenv("MM10_INDEX", "/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10")
sheets <- file.path(lab, "workdir/DPA/samplesheets")
sorted <- file.path(lab, "workdir/aligned.aug10/sorted")
tables <- "04_reference/tables"
dir.create(tables, showWarnings = FALSE, recursive = TRUE)
keys <- c(H3K27ac_sources = "fragments", ATAC_sources = "fragments",
          bam_sources = "polycomb", bam_metadata = "variant")
sample_sheets <- c("K119ubsamples_instance_peaksonly", "K119ubsamples_instance_peaksonly_v3",
                   "K27acsamples_instance_peaksonly", "K27me3samples_instance_peaksonly",
                   "260221_H3K36me2", "260221_H3K36me3")

# 1. Preserve missing paths. Other versions of a BAM may have different
# alignment commands even when they have the same library name.
key_rows <- lapply(names(keys), function(name) {
  study <- keys[[name]]
  x <- read.delim(file.path("../investigations", study, "results", paste0(name, ".tsv")))
  data.frame(source = name, assay = if (study == "fragments") x$assay else x$mark, bam = x$bam)
})
sheet_rows <- lapply(sample_sheets, function(name) {
  x <- read.csv(file.path(sheets, paste0(name, ".csv")), fileEncoding = "UTF-8-BOM")
  data.frame(source = name, assay = x$Factor, bam = x$bamReads)
})
ub <- Sys.glob(file.path(sorted, "P12/index_*_early_*_H2AK119ub_*_aligned_reads.bam"))
gst <- Sys.glob(file.path(sorted, "*_Bap1_Math1_*_GST-MeCP2_*_aligned_reads.bam"))
gst <- gst[!startsWith(basename(gst), "._")]
paths <- bind_rows(key_rows, sheet_rows, data.frame(source = "early_bams", assay = "P12_ub", bam = ub),
                   data.frame(source = "GST_BAM", assay = "GST", bam = gst))
print(count(paths, source, assay))

# 2. Decode the program record and its arguments. Presence of a path in
# a header is evidence for the historical command, not current availability.
pysam <- reticulate::import("pysam", convert = FALSE)
shlex <- reticulate::import("shlex")
inspect_header <- function(path) {
  if (!file.exists(path)) return(data.frame(bam = path, status = "path_missing"))
  b <- pysam$AlignmentFile(path, "rb")
  on.exit(b$close())
  programs <- reticulate::py_to_r(b$header$to_dict())$PG
  mapper <- Filter(function(p) identical(p$PN, "bowtie2"), programs)
  if (length(mapper) != 1) return(data.frame(bam = path, status = "unresolved", n_mapper = length(mapper)))
  command <- unlist(shlex$split(gsub('^"|"$', "", mapper[[1]]$CL)))
  index <- command[match("-x", command) + 1L]
  mates <- command[which(command %in% c("-1", "-2")) + 1L]
  indexed <- reticulate::py_to_r(b$has_index())
  data.frame(bam = path, status = "read", index, bowtie = mapper[[1]]$VN,
    has_fq_pair = length(mates) == 2L && all(file.exists(mates)), paired = length(mates) == 2L,
    mapped = if (indexed) reticulate::py_to_r(b$mapped) else NA,
    unmapped = if (indexed) reticulate::py_to_r(b$unmapped) else NA,
    contigs = reticulate::py_to_r(b$nreferences), bytes = file.size(path), path_matches = index == expected)
}
example <- inspect_header(paths$bam[1])
print(example)
headers <- bind_rows(lapply(unique(paths$bam), inspect_header))
joined <- left_join(paths, headers, by = "bam", relationship = "many-to-one")
print(count(headers, status, path_matches, has_fq_pair))
print(head(filter(joined, status != "read")))
data.table::fwrite(joined, file.path(tables, "alignment_sources.tsv"), sep = "\t", na = "NA")
cat("Saved", nrow(joined), "records for", nrow(headers), "unique paths in", tables, "\n")
