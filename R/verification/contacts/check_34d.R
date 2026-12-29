# Rscript verification/contacts/check_34d.R
# All original chromatin and fractional means came through the same
# float32 tile source. Permit only double summation and Excel conversions.
source("verification/contacts/compare.R")
source("shared/formats.R")
out <- "34_regional/tables"
bins <- readRDS(file.path(out, "multi25.rds"))
ref <- as.data.table(read_parquet("/data2/codex/work/retained/contacts/multi25.parquet"))
exact <- c("start","end","nref","ncg","b100","ntss",grep("_bp$|_n$", names(ref), value = TRUE))
checks <- list(bins = check_columns(bins, ref, "per library and 25 kb bin", exact = exact, tolerance = 1e-13, relative = 1e-14))
file <- "multi25_libraries.tsv.gz"
checks$release <- check_columns(fread(file.path(out, file)), fread(file.path("../investigations/contacts/results",file)),
             "masked switches", keys = c("chrom", "start", "end"), exact = exact, tolerance = 1e-12, relative = 5e-10)
probes <- fread(file.path(out, "multi25_probes.tsv.gz"))
stopifnot(all(probes$error <= probes$allowance), uniqueN(probes, by = c("chrom","start")) == 57L)
print(probes[, .(n = .N, largest = max(error)), by = allowance])
write_comparisons(checks, "34d.tsv")
