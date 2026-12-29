# 32_promoters/section_32i_distance_profiles.R
# How much more often than expected does a promoter contact each flanking bin?
# Unit  a 5 kb promoter bin, signed offset and Hi-C library
# Inputs  32b raw diagonals, 32g autosomal genes and 32h visibility factors
# Outputs  32_promoters/tables/contacts/profiles/*.rds including per-chromosome checks
# Working directory  research/R. Rscript 32_promoters/section_32i_distance_profiles.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
source("32_promoters/promoter_profiles.R")
setDTthreads(1L)
root <- "32_promoters/tables"
directory <- file.path(root, "contacts")
out <- file.path(directory, "profiles")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
genes <- readRDS(file.path(root, "annotated_genes.rds"))
ages <- c("adult", "P13")
methods <- c("raw", "vc", "ice")
chromosomes <- paste0("chr", 1:19)
# Process all chromosomes unless an explicit subset is requested.
requested <- Sys.getenv("HIC_PROMOTER_CHROMS", "")
if (nzchar(requested)) chromosomes <- strsplit(requested, ",", fixed = TRUE)[[1L]]
stopifnot(all(chromosomes %in% paste0("chr", 1:19)))

# 32i.1  A single expectation includes all eligible pairs at that distance
# The three factors use identical raw counts. ICE has additional excluded
# rows, so retain each mask and its denominator throughout.
for (age in ages) {
    weights <- setNames(lapply(methods, function(name) {
        readRDS(file.path(directory, paste0(age, "_", name, "_weights.rds")))
    }), methods)
    for (ch in chromosomes) {
        promoters <- genes[chrom == ch]
        annotations <- lapply(weights, function(tab) tab[chrom == ch])
        coordinates <- list(promoters$name, as.character(contact_offsets), contact_samples)
        empty <- array(NA_real_, c(nrow(promoters), length(contact_offsets), length(contact_samples)), dimnames = coordinates)
        values <- setNames(lapply(methods, function(name) list(single = empty, smoothed = empty)), methods)
        pairs <- lapply(annotations, function(x) promoter_pairs(promoters$tbin, x$valid))
        denominator <- lapply(annotations, function(x) eligible_pairs(x$valid))
        expected <- probes <- list()
        for (sample in contact_samples) {
            file <- file.path(root, "maps", paste0(age, "_", sample, "_", ch, ".rds"))
            counts <- readRDS(file)
            for (method in methods) {
                support <- annotations[[method]]
                stopifnot(all(support$start == (seq_len(nrow(counts)) - 1L) * 5000L))
                w <- support[[paste0(sample, "_weight")]] * support$valid
                curve <- contact_expectation(counts, w, support$valid, denominator[[method]])
                p <- pairs[[method]]
                scores <- promoter_scores(counts, w, curve, p)
                values[[method]]$single[, , sample] <- scores$single
                values[[method]]$smoothed[, , sample] <- scores$smoothed
                id <- paste(method, sample)
                expected[[id]] <- data.table(age, method, sample, chrom = ch, distance_bp = 5000L * 0:max_lag,
                                             expected = curve, n_valid = denominator[[method]])
                direct <- probe_promoters(counts, w, curve, promoters, p, scores)
                good <- abs(direct$single - direct$direct) <= 1e-8 + 1e-6 * abs(direct$direct) &
                        abs(direct$smoothed - direct$average) <= 1e-8 + 1e-6 * abs(direct$average)
                if (!all(good)) { print(direct[!good][1]); stop("Unexpected normalized pixel") }
                probes[[id]] <- cbind(data.table(age, method, sample, chrom = ch), direct)
            }
        }

        # 32i.2  Verify common eligibility before saving the two widths ------
        for (method in methods) {
            by_width <- values[[method]]
            for (k in seq_along(by_width)) {
                width <- c(1L, 3L)[k]
                y <- by_width[[k]]
                for (s in seq_along(contact_samples)) stopifnot(all(is.finite(y[, , s]) == pairs[[method]]$valid))
                path <- file.path(out, paste0(age, "_", method, "_", width, "_", ch, ".rds"))
                save_promoter_profiles(y, path)
            }
        }
        qc <- list(expected = rbindlist(expected), probes = rbindlist(probes))
        saveRDS(qc, file.path(out, paste0(age, "_", ch, "_checks.rds")))
        cat(age, ch, nrow(promoters), "promoters,", sum(pairs$ice$valid), "valid ICE pairs\n")
    }
}
cat("Saved one-pixel and nine-pixel profiles with distance checks in", out, "\n")
