# Rscript verification/external/check_70a.R
source("verification/core/compare.R")
old <- "../investigations/tet_reference/results"
checks <- list()
for (file in c("public_sources.tsv","input_hashes.tsv")) {
  key <- if (file=="public_sources.tsv") "file" else "path"
  checks[[file]] <- compare_tables(file.path("70_purkinje/tables",file),file.path(old,file),file,key)
}
save_comparison(do.call(rbind,checks),"verification/external/70a.tsv")
