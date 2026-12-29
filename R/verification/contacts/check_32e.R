# Rscript verification/contacts/check_32e.R
# Verify full and summit BED inputs exactly and all workbook
# values to within the uncertainty from Excel numeric conversion.
source("verification/contacts/compare.R")
source("shared/formats.R")
out <- "32_promoters/tables"
reference <- "/data2/codex/work/retained/contacts"
checks <- list()
files <- fread(file.path(out, "peak_source.tsv"))
prior <- fread("../investigations/contacts/results/annotation_files.tsv")
checks$files <- check_columns(files, prior[path %in% files$path], "peak and PC1 files", "path")
for (label in fread(file.path(out, "peak_windows.tsv"))$assay) {
    a <- readRDS(file.path(out, "peaks", paste0(label, ".rds")))
    b <- read_parquet(file.path(reference, paste0("peaks_", label, ".parquet")))
    stopifnot(identical(a$FDR < .05, b$FDR < .05), identical(sign(a$Fold), sign(b$Fold)))
    checks[[label]] <- check_columns(a, b, label, exact = c("start", "end", "mid", "summit_s", "summit_e"),
                                     tolerance = 2e-14, relative = 1e-14)
}
write_comparisons(checks, "32e.tsv")
