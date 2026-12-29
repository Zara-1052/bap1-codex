# 36_architecture/section_36j4_boundary_molecules.R
# Can local boundary change explain molecular divergence within the regional trend?
# Unit  one unambiguous S6 interval on the 25 kb common-support grid
# Inputs  36j1 inferred assignments, 36d3 wide profiles, 34d library measurements
# Outputs  36_architecture/tables/{boundary_molecular.tsv,boundary_assays.rds,
#          boundary_assay_support.tsv.gz}
# Working directory  research/R. Rscript 36_architecture/section_36j4_boundary_molecules.R

suppressPackageStartupMessages(library(data.table))
source("36_architecture/megabases.R")
source("36_architecture/boundaries.R")
source("36_architecture/contrast_statistics.R")
source("36_architecture/molecular_profiles.R")
setDTthreads(1L)
out <- "36_architecture/tables"
grid <- readRDS(file.path(out, "grid.rds"))
s6 <- readRDS(file.path(out, "s6.rds"))
regions <- after_export(fread(file.path(out, "wide_profiles.tsv.gz")))
panel <- readRDS("34_regional/tables/multi25.rds")
metadata <- readRDS(file.path(out, "omics.rds"))$metadata
libraries <- fread(file.path(out, "libraries.tsv"))$id
marks <- c("hmc","mc","total","fraction","ub","ac","me3")
keys <- c("chrom","start","end")
minimum <- 100L

# 36j4.1  Keep a shared molecular denominator across the comparison --------
# Only unique probability matches may enter. An eligible sub-bin needs
# at least 100 complete CpGs and a regional change in partner CpG.
inferred <- after_export(stage_probabilities(s6, TRUE))
stopifnot(!anyDuplicated(panel, by = keys))
data <- merge(inferred, panel[clean == TRUE], by = keys, sort = TRUE)
data[, idx := megabase_index(chrom, start, grid)]
data[, region := regions$mature[match(idx, regions$index)]]
data[, eligible := is.finite(region) & ncg >= minimum]
print(data[, .N, by = .(with_atlas = is.finite(region), sites = ncg >= minimum)])
write_precise(data[, .(chrom, start, end, idx, region, ncg, eligible)], file.path(out, "boundary_assay_support.tsv.gz"))
d <- data[eligible == TRUE]

# 36j4.2  Retain assay units and independently measured libraries ----------
# DNA values are percentages. Convert protein measurements to percent
# ranks within each library using the same jointly eligible bins.
groups <- list()
for (label in marks) {
    samples <- list()
    for (age in c("P12","adult")) for (genotype in c("ctrl","mut")) {
        ids <- metadata[stage == age & condition == genotype & mark == label, track]
        raw <- as.matrix(d[, ..ids])
        values <- if (label %in% c("ub","ac","me3")) {
            apply(raw, 2L, rank) * 100 / nrow(d)
        } else raw * 100
        samples[[paste(age, genotype, sep = "_")]] <- values
    }
    groups[[label]] <- samples
}
groups$pc <- split_hic(as.matrix(d[, ..libraries]))

# 36j4.3  Compare unadjusted and regional-adjusted changes ----------------
# A partial slope cannot establish a direct effect of a boundary. Both
# external predictors derive from contacts in overlapping atlas cells.
predictor <- standardize_mb(d$S4 - d$S2)
chromosomes <- model.matrix(~ factor(chrom, levels = sort(unique(chrom), method = "radix")), data = d)[,-1L]
baseline <- cbind(level = standardize_mb(d$S4 + d$S2), region = standardize_mb(d$region), chromosomes)
results <- list()
for (model in c("none","regional")) for (key in names(groups)) {
    y <- groups[[key]]
    ok <- complete.cases(do.call(cbind, y))
    selected <- lapply(y, function(value) value[ok, , drop = FALSE])
    control <- if (model == "none") NULL else baseline[ok, ]
    fit <- assay_projection(predictor[ok], selected, d$chrom[ok], control)
    estimates <- fit$results[, !"rho"]
    estimates[, contrast := early_label(contrast)]
    results[[length(results) + 1L]] <- cbind(model = model, measure = key, estimates)
}
summary <- rbindlist(results)
print(summary[model == "regional" & contrast == "interaction", .(measure, bins, estimate, lo, hi, r)])
saveRDS(list(rows = d[, ..keys], predictor = predictor, baseline = baseline, groups = groups),
        file.path(out, "boundary_assays.rds"))
write_precise(summary, file.path(out, "boundary_molecular.tsv"))
cat("Saved", nrow(summary), "molecular boundary comparisons in", out, "\n")
