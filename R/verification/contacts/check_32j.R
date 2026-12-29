# Rscript verification/contacts/check_32j.R
# All original gene keys, eligibility masks and annotation labels are
# exact. Continuous values allow 1e-11 for summation of weighted activity.
source("verification/contacts/compare.R")
source("shared/formats.R")
base <- "32_promoters/tables/contacts"
old <- "/data2/codex/work/retained/contacts/promoter_contacts"
specifications <- list.files(old, "^features_.*[.]parquet$")
point <- Sys.getenv("HIC_PROMOTER_EXAMPLE", "")
subset <- Sys.getenv("HIC_PROMOTER_FEATURE", "")
if (nzchar(subset)) specifications <- paste0("features_", subset, ".parquet")
stopifnot(length(specifications) > 0)
checks <- list()
for (file in specifications) {
    tag <- sub(".parquet$", "", file)
    path <- file.path(base, paste0(tag, if (nzchar(point)) paste0("_", point), ".rds"))
    x <- readRDS(path)
    y <- as.data.table(read_parquet(file.path(old, file)))
    if (nzchar(point)) y <- y[chrom == point]
    stopifnot(identical(names(x), names(y)), !anyDuplicated(x$name))
    checks[[tag]] <- check_columns(x, y, tag,
                    exact = c("start","end","length","tss","local_shares","domain_missing",grep("^audit_", names(x), value = TRUE)),
                    tolerance = 1e-11, relative = 1e-12)
}
write_comparisons(checks, paste0("32j", if (nzchar(point)) paste0("_", point), ".tsv"))
