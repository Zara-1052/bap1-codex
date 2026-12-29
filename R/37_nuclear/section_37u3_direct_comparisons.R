# 37_nuclear/section_37u3_direct_comparisons.R
# Do the broad and narrow conditional rankings differ in the same Bap1 libraries?
# Unit  paired Frank minus Zhao contrasts, one per biological library
# Inputs  37s2 matched library measurements, 37t2 split effects, 37u1 omissions
# Outputs  37_nuclear/tables/history_direct.tsv.gz and history_direct_splits.tsv
# Working directory  research/R. Rscript 37_nuclear/section_37u3_direct_comparisons.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
source("37_nuclear/history_overlap.R")
setDTthreads(1L)
out <- "37_nuclear/tables"
tracks <- subset(nuclear_tracks(), mark %in% history_marks)
pools <- dna_pools()
measurements <- as.data.table(tsv_decimal(file.path(out, "history_libraries_10g.tsv.gz")))
chromosomes <- fread(file.path(out, "history_chromosomes.tsv.gz"))
splits <- as.data.table(tsv_decimal(file.path(out, "temporal_split_effects_10g.tsv.gz")))

# 37u3.1  Match by method, assay, age and actual library -------------------
# This differs from comparing whether two separate intervals include zero.
# The source used a ten-digit file exchange before forming the difference.
ids <- c("model", "track", "mark", "method", "stage")
frank <- measurements[target == "Frank"]
zhao <- measurements[target == "Zhao"]
stopifnot(!anyDuplicated(frank, by = ids), identical(frank[, ..ids], zhao[, ..ids]))
difference <- frank[, ..ids]
difference[, contrast := frank$contrast - zhao$contrast]
direct <- library_tests(difference, tracks, pools, "model", by_batch = FALSE)
setnames(direct, "age", "stage")

# The all-chromosome point estimates are independent of how the
# uncertainty was calculated. Check all comparable arithmetic means.
jackknife <- dcast(chromosomes, model + stage + mark ~ target, value.var = "value")
agreement <- merge(direct[method != "average_log"], jackknife, by = c("model", "stage", "mark"), all = TRUE)
stopifnot(all(abs(agreement$delta - (agreement$Frank - agreement$Zhao)) < 1e-7))
print(direct[model %in% c("raw", "all_measured") & stage == "adult" & method != "average_log" &
             mark %in% c("ac","atac","ub","core_sum","focal_hmc"), .(model, mark, delta, lo, hi)])
write_precise(direct, file.path(out, "history_direct.tsv.gz"))

# 37u3.2  Report the four split differences as a range ---------------------
paired <- dcast(splits, model + stage + mark + method + c + h ~ target, value.var = "delta")
paired[, contrast := Frank - Zhao]
summary <- paired[, .(mean = mean(contrast), min = min(contrast), max = max(contrast)),
                  by = .(model, stage, mark, method)]
print(summary[model == "study_both" & stage == "adult" & method != "average_log" &
              mark %in% c("ac", "atac", "ub", "core_sum", "focal_hmc")])
write_precise(paired, file.path(out, "history_split_pairs.tsv"))
write_precise(summary, file.path(out, "history_direct_splits.tsv"))
cat("Saved paired history comparisons for biological libraries and held-out subsets in", out, "\n")
