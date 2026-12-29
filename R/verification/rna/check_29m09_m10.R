# Rscript verification/rna/check_29m09_m10.R
# Every disjoint part, parent width, overlap, depth and count is discrete.
# Sequence fractions and logs carried from 29m01 use the same 1e-12
# absolute and relative tolerance as there. Preserve original file order.
source("verification/rna/panel_checks.R")
files <- c("marker_parts.tsv.gz","marker_parts_sites.tsv.gz","marker_parts_transcripts.tsv")
check <- lapply(files,panel_check)
for (tag in c("ac","adult","me1","k4","ub")) {
  folder <- if (tag=="ub") "29_marker/extension" else "29_marker/tables"
  reference <- if (tag=="ub") "verification/rna/iterations/29_marker/counts" else panel_source
  for (suffix in c("_counts.tsv.gz","_checks.tsv")) {
    name <- paste0("marker_parts_",tag,suffix)
    check[[name]] <- panel_check(name,folder,reference,atol=0,rtol=0)
  }
}
write_checks(do.call(rbind,unname(check)),"verification/rna/29m09_m10.tsv")
