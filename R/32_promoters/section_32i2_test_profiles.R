# 32_promoters/section_32i2_test_profiles.R
# How reliably can one promoter or neighboring square be recovered in each library?
# Unit  one per-library distance expectation or one explicitly checked pixel
# Inputs  32i chromosome records. Outputs  32_promoters/tables/{expected_5kb,probe_5kb}.tsv.gz
# Working directory  research/R. Rscript 32_promoters/section_32i2_test_profiles.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
setDTthreads(1L)
out <- "32_promoters/tables"
folder <- file.path(out, "contacts/profiles")
chromosomes <- paste0("chr", 1:19)
settings <- CJ(age = c("adult", "P13"), chrom = chromosomes, sorted = FALSE)
records <- lapply(seq_len(nrow(settings)), function(i) {
    readRDS(file.path(folder, paste0(settings$age[i], "_", settings$chrom[i], "_checks.rds")))
})

# 32i2.1  Report the exact number of usable pairs per chromosome and distance
expected <- rbindlist(lapply(records, "[[", "expected"))
stopifnot(nrow(expected) == 19L * 2L * 6L * 3L * 417L,
          !anyDuplicated(expected, by = c("age", "method", "sample", "chrom", "distance_bp")))
print(expected[age == "adult" & method == "ice" & chrom == "chr19" & distance_bp == 100000L])
write_precise(expected, file.path(out, "expected_5kb.tsv.gz"))

# 32i2.2  Contrast the independent double sum with the original
# single-precision accumulation at the same valid observations.
checked <- rbindlist(lapply(records, "[[", "probes"))
checked[, c("single_error", "smoothed_error") := .(abs(single - direct), abs(smoothed - average))]
stopifnot(nrow(checked) == 19L * 2L * 6L * 3L * 15L)
print(checked[, .(probes = .N, largest_one = max(single_error), largest_nine = max(smoothed_error)),
              by = .(age, method)])
write_precise(checked, file.path(out, "probe_5kb.tsv.gz"))
cat("Saved complete distance and pixel diagnostics in", out, "\n")
