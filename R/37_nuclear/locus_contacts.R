# 37_nuclear/locus_contacts.R
# Convert a binned partner preference to one score per published locus.
source("shared/intervals.R")
source("32_promoters/cooler.R")

network_table <- function(directory, study, sample) {
    stem <- file.path(directory, "network", study, sample)
    path <- paste0(stem, ".rds")
    meta <- jsonlite::fromJSON(paste0(stem, ".json"))
    stopifnot(meta$details$sample == sample,
              meta$bins_sha == digest::digest(file = path, algo = "sha256"))
    readRDS(path)
}
locus_scores <- function(bins, loci) {
    hits <- GenomicRanges::findOverlaps(as_bed_ranges(loci), as_bed_ranges(bins), ignore.strand = TRUE)
    i <- S4Vectors::queryHits(hits)
    j <- S4Vectors::subjectHits(hits)
    bp <- pmin(loci$end[i], bins$end[j]) - pmax(loci$start[i], bins$start[j])
    weights <- Matrix::sparseMatrix(i = i, j = j, x = bp, dims = c(nrow(loci), nrow(bins)))
    covered <- Matrix::rowSums(weights)
    width <- loci$end - loci$start
    stopifnot(all(covered <= width))
    result <- data.table(support = covered / width)
    for (label in c("raw", "balanced")) {
        for (target in c("enh", "gene")) {
            fields <- paste(label, c("observed", "expected", "conditional", "oe"), target, sep = "_")
            values <- as.matrix(weights %*% as.matrix(bins[, ..fields]))
            # Sums of observed counts divided by sums of expectations
            # differ from a mean of binwise observed/expected ratios.
            value <- cbind(values[, 1] / values[, 2], values[, 1] / values[, 3], values[, 4] / covered)
            value[!is.finite(value)] <- NA_real_
            cols <- paste(label, c("uniform", "preference", "oe"), target, sep = "_")
            result[, (cols) := as.data.table(value)]
        }
    }
    result
}

score_correlation <- function(published, recalculated) {
    keep <- is.finite(published) & is.finite(recalculated)
    x <- published[keep]
    y <- recalculated[keep]
    if (length(x) < 2L) stop("Fewer than two finite pairs")
    data.table(n = length(x), r = cor(x, y), rho = cor(x, y, method = "spearman"),
               mean_a = mean(x), mean_b = mean(y))
}

# A row on the first chromosome contains all of its trans partners even
# in an upper-triangle file. Use direct KR division before restoring
# the squared median multiplier used by the network normalization.
direct_public_count <- function(grid, id, bins, rng) {
    map <- open_cooler(grid$sources$file[match(id, grid$sources$sample)])
    on.exit(map$close())
    index <- cooler_index(map, 25000L)
    good <- grid$valid[, id]
    stopifnot(grid$bins$chrom[1] == "chr1", all(bins$start == grid$bins$start[good]),
              all(bins$chrom == grid$bins$chrom[good]))
    candidates <- which(good & grid$fraction[, "enh"] > 0 & grid$bins$chrom == "chr1") - 1L
    # Same PCG64 engine and candidate order as the archived review.
    np <- reticulate::import("numpy", convert = FALSE)
    id0 <- as.integer(reticulate::py_to_r(rng$choice(np$array(candidates))))
    pixels <- read_pixels(map, index, id0, id0 + 1L)
    ids <- pixels$b + 1L
    area <- grid$fraction[ids, "enh"] * (good[ids] & grid$bins$chrom[ids] != "chr1")
    kept <- area > 0
    kr <- cooler_values(map[["bins/KR"]])
    observed <- sum(pixels$n[kept] * area[kept])
    corrected <- sum(pixels$n[kept] / kr[id0 + 1L] / kr[ids[kept]] * area[kept]) / median(1 / kr[good])^2
    row <- bins[sum(good[1:(id0 + 1L)])]
    stopifnot(abs(row$raw_observed_enh - observed) < 1e-8,
              abs(row$balanced_observed_enh - corrected) < 1e-8)
    data.table(sample = id, chrom = "chr1", bin_id = id0, raw = observed, balanced = corrected)
}
