# 36_architecture/section_36f4_public_range.R
# Is the lab's long-to-near preference change present in normal granule pools?
# Unit  a regional log ratio measured in one raw public pool or one Hi-C library
# Inputs  36b4 pooled Dip-C triangles, 36c profiles, 36f1 lab counts
# Outputs  36_architecture/tables/{public_range.rds,range_values.tsv.gz,
#          external_range_effects.tsv,external_range_scores.tsv}
# Working directory  research/R. Rscript 36_architecture/section_36f4_public_range.R

suppressPackageStartupMessages(library(data.table))
source("36_architecture/reference_changes.R")
source("36_architecture/contrast_statistics.R")
source("36_architecture/contact_range.R")
source("36_architecture/range_projection.R")
setDTthreads(1L)
out <- "36_architecture/tables"
grid <- readRDS(file.path(out, "grid.rds"))
data <- architecture_data(out)
lab <- readRDS(file.path(out, "range_amounts.rds"))
regions <- data$regions
normal_pools <- c("B14","B56","B21","B28","F14","F56","B7","B0","old","Astm","MLIm","Oligm","PC2m")

# 36f4.1  Pool counts before computing a ratio ----------------------------
# The common target and partner mask are identical to 36f1. A larger
# library contributes more contact counts to its pool. The partner-CpG
# predictor continues to weight cells equally within each age.
stopifnot(identical(regions$idx, lab$idx))
assignment <- range_bands(grid, regions, "common")
public <- amounts <- list()
for (label in normal_pools) {
    map <- unpack_map(contact_counts(label), nrow(grid))
    amounts[[label]] <- contact_amount(map, assignment)
    public[[label]] <- range_ratios(amounts[[label]])
    cat(label, sum(is.finite(public[[label]]$u10_near)), "finite regional ratios\n")
}

# 36f4.2  Keep the public maps fixed for both Hi-C normalizations ---------
# normal_age and normal_F are projections of the corresponding public
# age change. Their units match each lab measurement.
raw <- c(lab$profiles$raw_common, public)
balanced <- c(lab$profiles$balanced_common, public)
unweighted <- range_projections(data, raw, "raw", "common")
weighted <- range_projections(data, balanced, "balanced", "common")
wide <- range_values(regions, raw)
effects <- rbind(unweighted$effects, weighted$effects)
samples <- rbind(unweighted$samples, weighted$samples)
print(effects[predictor == "mature" & metric == "u10_near" & cov == "none",
              .(form, contrast, estimate, normal_age, normal_F)])
saveRDS(list(idx = regions$idx, amounts = amounts, public = public, common = wide),
        file.path(out, "public_range.rds"))
write_precise(wide, file.path(out, "range_values.tsv.gz"))
write_precise(effects, file.path(out, "external_range_effects.tsv"))
write_precise(samples, file.path(out, "external_range_scores.tsv"))
cat("Saved contact profiles for", length(raw), "libraries and pools in", out, "\n")
