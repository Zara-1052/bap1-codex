# From research/R in mariner_env run   Rscript verification/rna/check_18jl.R
source("verification/rna/local_checks.R")
source("shared/formats.R")
checks <- rbind(local_sheet("tile_context.tsv.gz"),
  local_sheet("tile_per_window.rds"),
  local_sheet("tile_detection.tsv.gz",c("split","direction","subset","flag")))
write_checks(checks,file.path(v,"18jl.tsv"))
