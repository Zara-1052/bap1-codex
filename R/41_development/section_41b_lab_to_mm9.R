# 41_development/section_41b_lab_to_mm9.R
# Can a lab peak or coding gene start be interrogated in the older mm9 calls?
# Unit: one valid lab summit or coding TSS with its original zero-based row.
# Inputs: 03a panels, mm10 to mm9 and mm9 to mm10 UCSC chains.
# Output: 41_development/tables/mm9_coordinates.rds
# Working directory: research/R
# Rscript 41_development/section_41b_lab_to_mm9.R

suppressPackageStartupMessages(library(dplyr))
source("41_development/reciprocal.R")
reference <- file.path(Sys.getenv("BAP1_WORK", "/data2/codex/work"), "reference_data")
regions <- "03_regions/tables"
tables <- "41_development/tables"
dir.create(tables, recursive = TRUE, showWarnings = FALSE)
to9 <- rtracklayer::import.chain(file.path(reference, "mm10ToMm9.over.chain"))
to10 <- rtracklayer::import.chain(file.path(reference, "mm9ToMm10.over.chain"))
panels <- c("atac", "ub", "ac", "me3", "ring", "genes")
data.table::setDTthreads(2)

# 1. Number the full lab panel before removing duplicate or invalid summits.
# Strand is a probe of mapping orientation. All probes begin on plus.
lab_positions <- function(panel) {
  x <- data.table::fread(file.path(regions, paste0(panel, ".tsv.gz")), data.table = FALSE)
  x$row <- seq_len(nrow(x)) - 1L
  if (panel == "genes") x$center <- x$tss
  if ("valid_summit" %in% names(x)) x <- x[x$valid_summit, ]
  data.frame(assay = panel, row = x$row, chrom = x$chrom, center = x$center, strand = "+")
}
lab <- bind_rows(lapply(panels, lab_positions))
print(head(lab))

# 2. Preserve the start base and both sides of the 401 bp test interval.
# A second flag asks whether the wider neighborhood also maps consistently.
mm9 <- reciprocal_positions(lab, to9, to10) %>%
  rename(mm9_chrom = chrom, mm9_center = center, mm9_strand = strand)
coordinates <- bind_cols(lab, mm9)
stopifnot(!anyDuplicated(coordinates[c("assay", "row")]))
print(coordinates %>% group_by(assay) %>%
        summarise(total = n(), reciprocal = sum(!is.na(mm9_center)),
                  short = sum(ok401, na.rm = TRUE), long = sum(ok2k, na.rm = TRUE)))
print(head(filter(coordinates, is.na(mm9_center) | !ok401)))
saveRDS(coordinates, file.path(tables, "mm9_coordinates.rds"))
cat("Saved the full mapping with failed rows in", tables, "\n")
