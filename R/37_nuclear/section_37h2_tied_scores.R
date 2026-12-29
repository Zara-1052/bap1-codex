# 37_nuclear/section_37h2_tied_scores.R
# Can a last-bit difference separate equal raw contact scores at two windows?
# Unit  each of 195 matched enhancer windows in the four Etv1 maps
# Inputs  37e raw counts, 37h public scores
# Outputs  37_nuclear/tables/uniform_rank_sensitivity.tsv and
#          37_nuclear/historical/public_check_blas.tsv
# Working directory  research/R. Rscript 37_nuclear/section_37h2_tied_scores.R

suppressPackageStartupMessages({ library(data.table); library(GenomicRanges) })
source("shared/precision.R")
source("37_nuclear/locus_contacts.R")
setDTthreads(1L)
out <- "37_nuclear/tables"
series <- "public_unmasked"
loci <- fread(file.path(out, "enh_loci.tsv.gz"))
published <- c("d8_ctrl5j", "d8_KD", "d14_ctrl5j", "d14_KD")
grid <- readRDS(file.path(out, "public_unmasked_grid.rds"))
scores <- fread(file.path(out, "public_by_locus.tsv.gz"))
tests <- fread(file.path(out, "public_check.tsv"))
np <- reticulate::import("numpy", convert = FALSE)

# 37h2.1  Same ratio, two evaluation orders --------------------------------
# The raw uniform denominator is constant within one source chromosome.
# Factor this constant out of the sum to keep ties at equal numerators
# and equal support. Reproduce the original BLAS operation separately.
details <- list()
for (k in seq_along(published)) {
    id <- grid$sources$sample[k]
    bins <- network_table(out, series, id)
    blocks <- readRDS(file.path(out, "network", series, paste0(id, "_blocks.rds")))
    n <- blocks$size[, "all"]
    pair_rate <- blocks$raw[, , 14L, 14L] / outer(n, n)
    uniform <- pair_rate %*% blocks$size
    # The same 19 by 19 matrix product with the source's double-precision
    # BLAS reduction. The mathematical operation is verified directly in R.
    replay <- array_from_file(np$matmul(np$ascontiguousarray(pair_rate), np$ascontiguousarray(blocks$size)))
    stopifnot(max(abs(uniform - replay)) < 1e-8)
    overlap <- GenomicRanges::findOverlaps(as_bed_ranges(loci), as_bed_ranges(bins))
    i <- S4Vectors::queryHits(overlap)
    j <- S4Vectors::subjectHits(overlap)
    bp <- pmin(loci$end[i], bins$end[j]) - pmax(loci$start[i], bins$start[j])
    edges <- data.table(i, j, bp, observed = bp * bins$raw_observed_gene[j],
                        old_expected = bp * replay[match(bins$chrom[j], blocks$chrom), 2L])
    setorder(edges, i, j)
    summary <- edges[, .(covered = sum(bp), numerator = sum(observed),
                         former_denominator = Reduce("+", old_expected)), by = i]
    stopifnot(identical(summary$i, seq_len(nrow(loci))))
    summary[, denominator := covered * uniform[match(loci$chrom, blocks$chrom), "gene"]]
    summary[, historical := numerator / former_denominator]
    summary[, common_factor := numerator / denominator]
    summary[, direct := scores[sample == id, raw_uniform_gene]]
    summary[, c("direct_rank", "historical_rank", "common_rank") :=
                .(rank(direct), rank(historical), rank(common_factor))]
    summary[, c("sample", "locus", "chrom", "start", "end") :=
                .(id, loci$locus, loci$chrom, loci$start, loci$end)]
    details[[k]] <- summary
}

# 37h2.2  Replay all uniform raw gene correlations, retaining both ranks ----
# This branch changes only a diagnostic against published measurements.
# It does not enter the balanced preference estimates or the lab contrasts.
audit <- rbindlist(details)
print(audit[historical_rank != direct_rank | historical_rank != common_rank,
            .(sample, locus, numerator, covered, historical_rank, direct_rank, common_rank)])
history <- copy(tests)
for (k in seq_along(published)) {
    observed <- details[[k]]$historical
    replay <- score_correlation(loci[[published[k]]], observed)
    history[comparison == published[k] & score == "raw_uniform_gene", (names(replay)) := replay]
}
for (k in c(1L, 3L)) {
    contrast <- if (k == 1L) "d8_log2KD" else "d14_log2KD"
    y <- log2(details[[k + 1L]]$historical / details[[k]]$historical)
    replay <- score_correlation(loci[[contrast]], y)
    history[comparison == contrast & score == "raw_uniform_gene", (names(replay)) := replay]
}
print(cbind(tests[score == "raw_uniform_gene", .(comparison, direct_rho = rho)],
            historical_rho = history[score == "raw_uniform_gene", rho]))
write_precise(audit, file.path(out, "uniform_rank_sensitivity.tsv"))
write_precise(history, "37_nuclear/historical/public_check_blas.tsv")
cat("Saved the within-chromosome tie diagnostic and the historical calculation\n")
