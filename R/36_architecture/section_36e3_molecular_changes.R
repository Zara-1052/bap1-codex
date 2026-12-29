# 36_architecture/section_36e3_molecular_changes.R
# Is a normal contact trajectory related to where molecular changes appear?
# Unit  one megabase per assay and one projected slope per biological library
# Inputs  36c reference, 36e1–2 assays, 33k switch labels
# Outputs  36_architecture/tables/{omics_effects.tsv,omics_projections.tsv,
#          omics_eligible.rds,examples.tsv}
# Working directory  research/R. Rscript 36_architecture/section_36e3_molecular_changes.R

suppressPackageStartupMessages(library(data.table))
source("36_architecture/reference_changes.R")
source("36_architecture/contrast_statistics.R")
source("36_architecture/molecular_profiles.R")
setDTthreads(1L)
out <- "36_architecture/tables"
data <- architecture_data(out)
regions <- data$regions
profiles <- molecular_profiles(regions)
axes <- normal_changes(regions)
adjustments <- profile_covariates(regions)
gene_table <- fread(file.path(out, "genes.tsv.gz"))
atlas <- fread("33_compartments/tables/switch_atlas.tsv",
               select = c("name","P13_change","adult_change","did","adult","control_age"))
selected <- c("Gabra6","Pmepa1","Bend7","Ntn1","Pkdcc","Clip4","Svil","Adgrl2","Pced1b")

# 36e3.1  Measure the 5hmCG association first ----------------------------
# Use the support common to every pool for this mark, including both
# genotypes. The unit is now a percentage point per SD of normal change.
complete_h <- complete.cases(do.call(cbind, profiles$hmc))
x <- standardize_mb(axes$mature[complete_h])
hmc <- lapply(profiles$hmc, function(values) values[complete_h, , drop = FALSE])
main <- assay_projection(x, hmc, regions$chrom[complete_h])
print(main$results[, .(contrast = early_label(contrast), estimate, lo, hi, chr_lo, chr_hi, r)])

# 36e3.2  Change the molecular outcome and normal age window ---------------
# Recompute the predictor SD on each outcome's eligible regions. The
# sequence and cell-type adjustments were defined before these omissions.
effects <- samples <- eligible <- list()
predictors <- c("mature","neonatal","early","late","aged","h_age","same_day","stage","life")
for (mark in names(profiles)) {
    available <- profiles[[mark]]
    keep <- complete.cases(do.call(cbind, available))
    groups <- lapply(available, function(y) y[keep, , drop = FALSE])
    eligible[[mark]] <- regions$idx[keep]
    cat(mark, "with", sum(keep), "windows and group sizes", vapply(groups, ncol, 1L), "\n")
    for (axis in predictors) {
        changes <- standardize_mb(axes[[axis]][keep])
        settings <- if (axis == "mature") c("none","base","comp") else "none"
        for (setting in settings) {
            control <- if (setting == "none") NULL else adjustments[[setting]][keep, , drop = FALSE]
            fit <- assay_projection(changes, groups, regions$chrom[keep], control)
            result <- fit$results
            result[, `:=`(mark = mark, axis = axis, cov = setting, contrast = early_label(contrast))]
            effects[[length(effects) + 1L]] <- result
            if (axis != "mature") next
            for (i in seq_along(groups)) {
                index <- if (length(groups) == 4L) i - 1L else i + 1L
                samples[[length(samples) + 1L]] <- data.table(mark, cov = setting, group = index,
                  within_group = seq_along(fit$slopes[[i]]) - 1L, estimate = fit$slopes[[i]], track = colnames(groups[[i]]))
            }
        }
    }
}
associations <- rbindlist(effects)
print(associations[axis == "mature" & contrast == "adult" & cov == "none",
                   .(mark, bins, estimate, lo, hi, r)])

# 36e3.3  Revisit the original examples with the stricter mask ------------
# A named locus need not qualify here. Section 36d3 preserves the broader
# results for both transcription starts and midpoints.
labels <- gene_table[name %in% selected, .(idx, name, tss, abundant)]
cat("Excluded from this grid", setdiff(selected, labels$name), "\n")
location <- cbind(regions[, .(idx, chrom, center, start, end, n25, n100, raw_B0, raw_B14, raw_B21,
                                raw_B56, raw_old)], axes[, .(mature, h_age, aged)])
for (key in c("pc","transAB","raw_color")) {
    delta <- hic_contrasts(data$lab[[key]])
    for (contrast in colnames(delta)) set(location, j = paste0(key, "_", contrast), value = delta[, contrast])
}
examples <- atlas[location[labels, on = "idx"], on = "name"]
print(examples[, .(name, idx, mature, h_age, aged, pc_interaction, control_age)])
saveRDS(eligible, file.path(out, "omics_eligible.rds"))
write_precise(associations, file.path(out, "omics_effects.tsv"))
write_precise(rbindlist(samples), file.path(out, "omics_projections.tsv"))
write_precise(examples, file.path(out, "examples.tsv"))
cat("Saved", nrow(associations), "contact and molecular associations in", out, "\n")
