# 36_architecture/section_36f1_contact_range.R
# Does normal partner composition also predict a change in cis distance?
# Unit  one source megabase and its contacts by separation in each library
# Inputs  36a2 raw and balanced maps, 36c1–2 common profiles
# Outputs  36_architecture/tables/{range_amounts.rds,range_lab_values.tsv.gz,
#          range_effects.tsv,range_scores.tsv}
# Working directory  research/R. Rscript 36_architecture/section_36f1_contact_range.R

suppressPackageStartupMessages(library(data.table))
source("36_architecture/reference_changes.R")
source("36_architecture/contrast_statistics.R")
source("36_architecture/contact_range.R")
source("36_architecture/range_projection.R")
setDTthreads(1L)
out <- "36_architecture/tables"
grid <- readRDS(file.path(out, "grid.rds"))
data <- architecture_data(out)
regions <- data$regions
design <- data.table(form = c("raw","raw","balanced"), partners = c("full","common","common"))

# 36f1.1  Inspect the denominators in a single source region -------------
# For this P13 control compare ≥10 Mb to 1–9 Mb cis partners. A bin
# with no nearby partner cannot contribute a finite log ratio.
first_id <- data$libraries[1L]
first_map <- unpack_map(contact_counts(first_id), nrow(grid))
common <- range_bands(grid, regions, "common")
counts <- contact_amount(first_map, common)
first <- cbind(regions[, .(chrom, center, idx)], as.data.table(counts))
first[, long_over_near := log2(u10 / near)]
print(head(first))
print(first[near == 0L])

# 36f1.2  Compare raw, common and balanced maps ---------------------------
# The full set allows any autosomal partner. The common mask requires
# both ends in the 36c1 set. Excluding self contacts in the share recovers
# 100 times the long cis weight in the composition calculation.
amounts <- profiles <- results <- list()
for (row in seq_len(nrow(design))) {
    form <- design$form[row]
    partners <- design$partners[row]
    name <- paste(form, partners, sep = "_")
    assignment <- range_bands(grid, regions, partners)
    counts <- scores <- list()
    for (j in seq_along(data$libraries)) {
        id <- data$libraries[j]
        map <- unpack_map(contact_counts(id, form), nrow(grid))
        counts[[id]] <- contact_amount(map, assignment)
        scores[[id]] <- range_ratios(counts[[id]])
        if (partners == "common") {
            weight <- data$lab[[paste0(form, "_w_ultra")]][, j]
            stopifnot(max(abs(scores[[id]]$share - 100 * weight)) <= 1e-6)
        }
        cat(name, id, sum(is.finite(scores[[id]]$u10_near)), "finite log ratios\n")
    }
    amounts[[name]] <- counts
    profiles[[name]] <- scores
    results[[name]] <- range_projections(data, scores, form, partners)
}

# 36f1.3  Relate the measured ratios to normal partner changes ------------
# The original later run extended the wide file with public pools.
# Save this first lab-only calculation separately.
effects <- rbindlist(lapply(results, "[[", "effects"))
samples <- rbindlist(lapply(results, "[[", "samples"))
print(effects[metric == "u10_near" & predictor == "mature" & cov == "none",
              .(form, partners, contrast, estimate, lo, hi, pearson)])
wide <- range_values(regions, profiles$raw_common)
saveRDS(list(idx = regions$idx, amounts = amounts, profiles = profiles, common = wide),
        file.path(out, "range_amounts.rds"))
write_precise(wide, file.path(out, "range_lab_values.tsv.gz"))
write_precise(effects, file.path(out, "range_effects.tsv"))
write_precise(samples, file.path(out, "range_scores.tsv"))
cat("Saved", nrow(effects), "range contrasts in", out, "\n")
