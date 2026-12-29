# Rscript verification/contacts/replay_37_failures.R
# The pre-fix files for these three interruptions can be reconstructed from
# the edited lines. Validate each full hash, then run the offending source
# statement alone on the corresponding real R measurements. No original
# modules are imported and no directories in the reference are changed.
source("shared/formats.R")
source("shared/precision.R")
library(data.table)
setDTthreads(1L)
out <- "37_nuclear/tables"
local <- file.path(tempdir(), "nuclear_errors")
dir.create(local)
sites <- readRDS(file.path(out, "lineage_timing_support.rds"))$eligible
chosen <- readRDS(file.path(out, "midpoint_weights.rds"))
high <- chosen[panel == "lineage" & adjustment == "unweighted" & strength == "tails" &
               activity == "strong" & direction == 1L]
sites[, weight := high$weight[match(source_index, high$source_index)]]
sites[is.na(weight), weight := 0]
stopifnot(abs(sum(sites$weight) - 1) < 1e-10)
write_precise(sites[, .(source_index, d4, d8, d14, etv, brd, wt_brd, nref, ncg,
                          etv_bound, inside_enh, weight)], file.path(local, "timing.tsv"))
python <- Sys.getenv("RETICULATE_PYTHON")
result <- file.path("verification/contacts", "37_failed_sources.tsv")
status <- system2(python, c("-B", "verification/contacts/replay_37_statements.py",
                             shQuote(local), shQuote(result)))
stopifnot(status == 0L, nrow(fread(result)) == 3L)
cat("Saved the three pre-fix hash and failure checks in", result, "\n")
