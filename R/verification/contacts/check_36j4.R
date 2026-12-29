source("verification/contacts/architecture.R")
source("shared/formats.R")
checks <- list(effects = verify_architecture("boundary_molecular.tsv"))
bins <- as.data.table(read_parquet("/data2/codex/work/retained/contacts/multi25.parquet",
                                   c("chrom","start","end","ncg","clean")))
recovered <- fread(file.path(original36, "recovered_boundaries.tsv.gz"))
setnames(recovered, c("chromosome","start (bp)","end (bp)"), c("chrom","start","end"))
reference <- fread(file.path(original36, "wide_profiles.tsv.gz"))
test <- merge(recovered, bins[clean == TRUE], by = c("chrom","start","end"), sort = TRUE)
test[, center := ((start + 500000L) %/% 1000000L) * 1000000L]
lookup <- reference[test, on = c("chrom","center"), which = TRUE]
test[, eligible := is.finite(reference$mature[lookup]) & ncg >= 100L]
actual <- fread(file.path(tables36, "boundary_assay_support.tsv.gz"))
checks$membership <- check_columns(actual, test, "25 kb assay support",
                         fields = c("chrom","start","end","ncg","eligible"))
write_comparisons(checks, "36j4.tsv")
