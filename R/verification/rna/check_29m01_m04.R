# Rscript verification/rna/check_29m01_m04.R
# Compare full-width memberships and all observed attributes in file
# order. Integer fields, coordinates, labels, FDR decisions, signs and
# missingness exact. Allow 1e-12 absolute and relative for log and
# density arithmetic and multiple pandas text conversions.
source("verification/rna/panel_checks.R")
files <- c("marker_region_sources.tsv","marker_consensus_audit.tsv","marker_regions.tsv.gz",
  "marker_reconstruction.tsv","marker_reconstruction_best.tsv","marker_reconstruction_inputs.tsv",
  "marker_regions_checked.tsv.gz","marker_interval_sizes.tsv","marker_interval_masks.tsv",
  "marker_extra_intervals.tsv.gz","marker_harmonized.tsv.gz","marker_consensus_recovery.tsv",
  "marker_same_threshold.bed.tsv.gz","marker_recovered.tsv.gz")
checks <- lapply(files,panel_check)
write_checks(do.call(rbind,checks),"verification/rna/29m01_m04.tsv")
# The Python inputs include densities, not base counts. Restore the
# integer numerator separately so a short sequence cannot hide an error.
basis <- fread(file.path(panel_source,"marker_regions.tsv.gz"))
expected <- basis[,.(row=.I,id,hidden=round(hidden*gene_bp),gc=round(gc*gene_bp),
                     cg=round(cg*gene_bp),unresolved=round(unresolved*gene_bp))]
actual <- fread("29_marker/tables/sequence_counts.tsv.gz")
write_checks(compare_sheet(as.data.frame(actual),as.data.frame(expected),"sequence_counts",
                           atol=0,rtol=0),"verification/rna/29m01_sequence.tsv")
