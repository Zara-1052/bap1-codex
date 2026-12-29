# 16_external_rna/section_16f2_decimal_import.R
# Can the file import change order among nearly tied coverage ratios?
# Unit    One recalculated mean per gene or transcript, track and feature
# Inputs  16f track_sources.tsv and coverage RDS tables
# Outputs 16_external_rna/imported/*.rds, tables/coverage_decimal_import.tsv
# From research/R in mariner_env run   Rscript 16_external_rna/section_16f2_decimal_import.R

source("shared/formats.R")
source("16_external_rna/decimal_import.R")
out <- "16_external_rna/tables"
coverage <- "16_external_rna/coverage"
imported <- "16_external_rna/imported"
dir.create(imported,recursive = TRUE,showWarnings = FALSE)
sources <- read.delim(file.path(out,"track_sources.tsv"))

# 16f2.1  Pass the independent mean through the same text-file boundary
# Two transcripts can contain identical signal area over slightly different
# widths. Their knockdown/control ratios can exchange rank after decimal
# conversion. Preserve the double-precision estimates from 16f separately.
changes <- lapply(seq_len(nrow(sources)),function(i) {
  name <- paste0(sources$kind[i],"_",sources$label[i],".rds")
  measurements <- readRDS(file.path(coverage,name))
  previous <- measurements$area/measurements$length
  stopifnot(identical(previous,measurements$mean_signal))
  measurements$mean_signal <- historical_import(previous)
  difference <- measurements$mean_signal-previous
  saveRDS(measurements,file.path(imported,name))
  data.frame(name,n = length(previous),changed = sum(difference != 0),max_abs = max(abs(difference)),
             crossed_one = sum((measurements$mean_signal >= 1) != (previous >= 1)))
})
summary <- do.call(rbind,changes)
print(summary)
readr::write_tsv(summary,file.path(out,"coverage_decimal_import.tsv"))
cat("Preserved independently generated imports in",imported,"\n")
