# 36_architecture/section_36g1_regional_correlations.R
# Do apparent contact effects instead follow a difference in the cells assayed?
# Unit  one megabase with support for both quantities, then a library slope
# Inputs  36c profiles, 36e2 molecular measurements and 36f1 range ratios
# Outputs  36_architecture/tables/{correlations.tsv,identity.tsv,
#          regional_features.rds,identity_models.rds}
# Working directory  research/R. Rscript 36_architecture/section_36g1_regional_correlations.R

suppressPackageStartupMessages(library(data.table))
source("36_architecture/regional_features.R")
setDTthreads(1L)
out <- "36_architecture/tables"
features <- regional_features(out)
d <- features$regions
effects <- features$effects
measures <- c("pc","raw_color","transAB","u10_near","u10_trans","trans_near","share",
              "hmc","mc","fraction","total","RNA_sum","RNA_sub","RNA_gene",
              "ub","ac","me3","k36me2","atac")

# 36g1.1  Compare adult PC1 and 5hmCG before adjusting either --------------
# The two assays share genomic locations. They need not use the same
# animal. Remove an unobserved regional DNA fraction only where required.
pc <- effects$pc$adult
hydroxyl <- effects$hmc$adult
observed <- is.finite(pc) & is.finite(hydroxyl)
cat(sum(observed), "joint regions, r =", cor(pc[observed], hydroxyl[observed]), "\n")
print(d[!observed, .(idx, chrom, center)])

# 36g1.2  Keep the finite intersection for each comparison -----------------
# RNA_gene covers fewer regions than the adult-only fragment measurement.
# For a single-age assay only an adult contrast is defined.
comparisons <- list()
for (contrast in rownames(four_groups)) {
    assays <- measures[vapply(effects[measures], function(x) contrast %in% names(x), TRUE)]
    for (first in assays) for (second in assays) {
        v <- effects[[first]][[contrast]]
        w <- effects[[second]][[contrast]]
        ok <- is.finite(v) & is.finite(w)
        comparisons[[length(comparisons) + 1L]] <- data.table(contrast = early_label(contrast),
             x = first, y = second, n = sum(ok), pearson = cor(v[ok], w[ok]),
             spearman = cor(v[ok], w[ok], method = "spearman"))
    }
}
correlations <- rbindlist(comparisons)
print(correlations[contrast == "adult" & x == "hmc" & y %in% c("pc","transAB","u10_near","RNA_gene")])

# 36g1.3  Vary the common granule anchor of non-granule contrasts ---------
# These profiles can absorb genuine maturation signal because several
# share P14 or P56 data. Compare the symmetric midpoint to other strains
# and a diverse pool. No mixture fraction is inferred by residualization.
sequence <- profile_covariates(d)$base
non_granule <- as.matrix(d[, .(raw_Astm, raw_MLIm, raw_Oligm, raw_PC2m)])
adjust_identity <- function(midpoint) cbind(sequence, standardize_mb(non_granule - midpoint))
models <- list(raw = NULL, base = sequence, adult = adjust_identity(d$raw_B56),
               sym = adjust_identity((d$raw_B56 + d$raw_B14) / 2),
               hybrid = adjust_identity((d$raw_F56 + d$raw_F14) / 2),
               diverse = adjust_identity(d$raw_D))
tests <- list()
for (assay in measures) {
    groups <- all_groups(features, assay)
    use <- complete.cases(do.call(cbind, groups))
    groups <- lapply(groups, function(x) x[use, , drop = FALSE])
    x <- standardize_mb(features$axes$mature[use])
    for (name in names(models)) {
        control <- if (is.null(models[[name]])) NULL else models[[name]][use, , drop = FALSE]
        fit <- assay_projection(x, groups, d$chrom[use], control)
        rows <- fit$results[, .(contrast = early_label(contrast), n = bins, r, estimate, se, lo, hi, df,
                               rep_min, rep_max, chr_lo, chr_hi, leave_chr_min, leave_chr_max)]
        tests[[length(tests) + 1L]] <- cbind(assay = assay, cov = name, sd_retained = population_sd(fit$x), rows)
    }
}
identity <- rbindlist(tests)
print(identity[assay %in% c("hmc","pc","ub") & contrast == "adult", .(assay, cov, estimate, lo, hi, r)])
saveRDS(features, file.path(out, "regional_features.rds"))
saveRDS(models, file.path(out, "identity_models.rds"))
write_precise(correlations, file.path(out, "correlations.tsv"))
write_precise(identity, file.path(out, "identity.tsv"))
cat("Saved", nrow(correlations), "correlations and", nrow(identity), "identity tests in", out, "\n")
