# Rscript verification/external/check_dyad_inputs.R
# Track the original source dates in ../investigations/*/results.
# Identity comes from the actual bytes and the sample/build declarations.
source("verification/core/compare.R")
data.table::setDTthreads(2L)
checks <- list()
for (key in c("gu_checks","li_checks","li_methylc_sources","li_regions_bed","external_files",
              "mm9_checks","TAB_sources","TAB_files")) {
  tab <- if (startsWith(key,"TAB")) "45_acquisition/tables" else "46_ring_dna/tables"
  archive <- if (startsWith(key,"TAB")) "../investigations/acquisition/results" else "../investigations/ring_dna/results"
  x <- read_tsv(file.path(tab,paste0(key,".tsv")))
  y <- read_tsv(file.path(archive,paste0(key,".tsv")))
  checks[[key]] <- compare_tables(x,y[names(x)],key)
}
save_comparison(do.call(rbind,checks),"verification/external/dyad_inputs.tsv")
