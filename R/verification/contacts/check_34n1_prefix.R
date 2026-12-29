# Rscript verification/contacts/check_34n1_prefix.R
# Validate every completed chromosome before resuming 34n1. Use the
# same limits as check_34n1.R, and keep each prefix audit separately.
source("verification/contacts/compare.R")
source("shared/formats.R")
folder <- "34_regional/tables/pilot25"
paths <- file.path(folder, paste0("chr", 1:19, ".rds"))
present <- file.exists(paths)
stopifnot(any(present), identical(which(present), seq_len(sum(present))))
chromosomes <- paste0("chr", seq_len(sum(present)))
x <- rbindlist(lapply(paths[present], readRDS))
stopifnot(identical(unique(x$chrom), chromosomes))
old <- as.data.table(read_parquet("/data2/codex/work/retained/contacts/pilot25.parquet"))
checks <- list(sites = check_columns(x, old[chrom %in% chromosomes], "pilot sites", c("chrom","start"),
                    exact = grep("_n_", names(old), value = TRUE), tolerance = 1e-12))
write_comparisons(checks, sprintf("34n1_prefix_%02i.tsv", sum(present)))
cat("PILOT_COMPLETED_CHROMOSOMES=", sum(present), "\n", sep = "")
