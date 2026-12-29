# 32_promoters/section_32j_promoter_features.R
# Do actual promoter contacts add information beyond distance and nearby regulatory activity?
# Unit  one primary gene, with one row per contact definition for later comparisons
# Inputs  32g annotated bins and genes, 32i promoter profiles
# Outputs  32_promoters/tables/contacts/features_*.rds and feature_eligibility.tsv
# Working directory  research/R. Rscript 32_promoters/section_32j_promoter_features.R

suppressPackageStartupMessages(library(data.table))
source("32_promoters/promoter_features.R")
setDTthreads(1L)
root <- "32_promoters/tables"
directory <- file.path(root, "contacts")
genes <- readRDS(file.path(root, "annotated_genes.rds"))
bins <- readRDS(file.path(root, "bins.rds"))
observed <- genes[primary == TRUE]
regions <- c("reg", "strict", "extragenic", "intragenic", "intergenic", "upstream", "downstream", "interior_distance")
models <- rbind(data.table(age = "adult", method = "vc", width = 3L, variant = regions),
                data.table(age = c("adult", "adult", "adult", "P13"), method = c("vc", "raw", "raw", "vc"),
                           width = c(1L, 3L, 1L, 3L), variant = "reg"),
                data.table(age = rep(c("adult", "P13"), each = 2L), method = "ice",
                           width = rep(c(1L, 3L), 2L), variant = "reg"))
models[, label := paste(age, method, width, variant, sep = "_")]
# An isolated sensitivity can be recomputed with the exact label below.
requested <- Sys.getenv("HIC_PROMOTER_FEATURE", "")
if (nzchar(requested)) models <- models[label == requested]
stopifnot(nrow(models) > 0L)
chromosomes <- paste0("chr", 1:19)
requested_chrom <- Sys.getenv("HIC_PROMOTER_EXAMPLE", "")
if (nzchar(requested_chrom)) chromosomes <- requested_chrom

# 32j.1  Follow one promoter and its most proximal eligible distance band --
# Use cis activity as a predictor even for promoters that fail the later
# contact test. The analysis population is defined separately below.
source <- observed[, ..source_fields]
basal <- baseline_activity(observed)
index <- if (nzchar(requested_chrom)) which(observed$chrom == requested_chrom)[1L] else which(observed$name == "Kirrel3")[1L]
example <- observed[index]
if (is.na(example$name)) example <- observed[1L]
positions <- neighboring_bins(example, bins[chrom == example$chrom])
profile <- read_promoter_profiles(directory, models$age[1], models$method[1], models$width[1], example$chrom)
one <- profile[example$name, , , drop = FALSE]
show <- which(bands[["20_50"]])
print(data.table(gene = example$name, offset = contact_offsets[show], partner_bin = positions$position[1L, show],
                 control_activity = positions$reg$wt[1L, show], mutant_activity = positions$reg$ko[1L, show],
                 first_sample = one[1L, show, 1L]))

# 32j.2  Compare candidate sets without changing the primary eligibility ---
# Testable means at least one such eligible regulatory bin. The main
# model also demands coverage of half of all offsets between 20 kb and 1 Mb.
make_features <- function(v, neighbors, contact, definition) {
    reg <- neighbors$reg
    valid <- contact$valid
    audit <- data.table(audit_valid = rowSums(valid) / sum(pair_allowed),
                        audit_candidates = rowSums(valid & reg$n > 0), audit_elements = rowSums(valid * reg$n))
    audit[, audit_primary := audit_valid >= .5 & audit_candidates > 0]
    kind <- if (definition %in% c("strict", "intergenic")) definition else "reg"
    candidate <- neighbors[[kind]]
    use <- location_filter(v, neighbors$position, definition)
    audit[, audit_testable := rowSums(candidate$n > 0 & valid & use)]
    feature <- list(audit)
    for (band in names(bands)) {
        inside <- matrix(rep(bands[[band]], each = nrow(v)), nrow(v))
        # Add contact weights to the regulatory set only. A separate
        # promoter class and noncandidate windows retain comparable scales.
        feature[[length(feature) + 1L]] <- candidate_features(candidate, inside & use, contact,
                                                              paste0("reg_", band), TRUE)
        feature[[length(feature) + 1L]] <- candidate_features(neighbors$prom, inside, contact,
                                                              paste0("prom_", band), FALSE)
        for (region in names(neighbors$quiet)) {
            feature[[length(feature) + 1L]] <- background_features(inside & neighbors$quiet[[region]],
                                                                   contact, region, band)
        }
    }
    profile <- do.call(cbind, feature)
    profile[, audit_maxabs := contact$maximum]
    stopifnot(all(is.finite(as.matrix(profile))))
    profile
}

# 32j.3  Preserve the original primary-gene order across chromosome reads --
# Seven additional VC specifications keep the same raw observations but
# restrict the eligible partners. The raw and ICE alternatives repeat the
# calculation under different valid masks and contact widths.
counts <- list()
for (spec in seq_len(nrow(models))) {
    config <- models[spec]
    profiles <- list()
    for (ch in chromosomes) {
        rows <- which(observed$chrom == ch)
        selected <- observed[rows]
        local <- neighboring_bins(selected, bins[chrom == ch])
        normalized <- read_promoter_profiles(directory, config$age, config$method, config$width, ch)
        stopifnot(all(selected$name %in% dimnames(normalized)[[1L]]))
        contact <- contact_inputs(normalized[selected$name, , , drop = FALSE])
        profiles[[ch]] <- cbind(data.table(index = rows), make_features(selected, local, contact, config$variant))
    }
    assembled <- rbindlist(profiles)[order(index)]
    i <- assembled$index
    assembled[, index := NULL]
    final <- cbind(source[i], basal[i], assembled)
    stopifnot(!anyDuplicated(final$name), !anyDuplicated(names(final)))
    eligibility <- final[, .(n = .N, n_testable = sum(audit_testable > 0)), by = audit_primary]
    counts[[spec]] <- cbind(config, eligibility)
    print(counts[[spec]])
    target <- feature_files(directory, config$age, config$method, config$width, config$variant)
    if (nzchar(requested_chrom)) target <- sub("[.]rds$", paste0("_", requested_chrom, ".rds"), target)
    saveRDS(final, target)
}
if (!nzchar(requested_chrom) && !nzchar(requested)) {
    fwrite(rbindlist(counts), file.path(root, "feature_eligibility.tsv"), sep = "\t")
}
cat("Saved", nrow(models), "promoter feature tables in", directory, "\n")
