# 39_contact_reviews/section_39a_partner_depth.R
# Are partner scores sensitive to averaging low-depth CpGs?
# Unit  an observed 5 kb DNA bin or one of three matched peak arms
# Inputs  01 released fractions and integer calls, 38c grid, 38m/n coordinates
# Outputs  tables/depth.tsv.gz, dna_check.tsv and depth_by_chr/
# Working directory  research/R. Rscript 39_contact_reviews/section_39a_partner_depth.R
#
# Return to chromosome counts before measuring precision. A large number
# of CpGs can still give an imprecise mean if a few sites have little depth.

source("shared/measurements.R")
source("shared/precision.R")
suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
out <- "39_contact_reviews/tables"
folder <- file.path(out, "depth_by_chr")
dir.create(folder, recursive = TRUE, showWarnings = FALSE)
inputs <- "38_gene_contacts/tables"
pools <- fread(file.path(inputs, "libraries.tsv"))
grid <- readRDS(file.path(inputs, "grid.rds"))
peaks <- readRDS(file.path(inputs, "peak_DNA.rds"))
mirrors <- readRDS(file.path(inputs, "mirrors.rds"))
anchors <- fread(file.path(inputs, "mirror_anchors.tsv.gz"))
autosomes <- paste0("chr", 1:19)
bin_bp <- 5000L
first <- as.integer(Sys.getenv("PARTNER_DNA_FIRST", "1"))
stopifnot(first %in% 1:19, identical(pools$offset, 0:15))

# 39a.1  Reconstruct the set measured by both ages and all genotypes --------
# Recheck how many CpGs each bin actually contains before evaluating
# differences between direct arithmetic and stored single precision.
for (ch in autosomes[first:19]) {
    sites <- read_sites(ch)
    raw <- list(P12 = read_counts("P12", ch), adult = read_counts("adult", ch))
    eligible <- rowSums(is.na(sites$milli), dims = 1L) == 0L
    stopifnot(identical(dimnames(sites$milli)[[2]], pools$sample_id))
    for (age in names(raw)) {
        d <- raw[[age]]
        stopifnot(identical(dimnames(d)[[2]], pools[stage == age, sample_id]),
                  all(d[, , 1] + d[, , 2] <= d[, , 3]))
        eligible <- eligible & rowSums(d[, , 3] + d[, , 4] > 0L) == 8L
    }
    g <- grid[chrom == ch]
    p <- peaks[chrom == ch]
    m <- mirrors[chrom == ch]
    a <- anchors[chrom == ch & peak %in% p$peak]
    positions <- sites$pos[eligible]
    bin <- match(positions %/% bin_bp, g$start %/% bin_bp)
    use <- !is.na(bin)
    count <- tabulate(bin[use], nbins = nrow(g))
    stopifnot(all(count == g$n))
    assigned <- list()
    for (side in c("same", "other", "anchor")) {
        records <- if (side == "anchor") a else m
        key <- switch(side, anchor = "anchor", same = "pos1", other = "pos2")
        site_index <- match(records[[key]], positions)
        group <- match(records$peak, p$peak)
        n <- tabulate(group, nbins = nrow(p))
        expected <- if (side == "anchor") p$n_anchor else p$n_pairs
        stopifnot(!anyNA(site_index), !anyNA(group), identical(positions[site_index], records[[key]]), all(n == expected))
        assigned[[side]] <- list(index = site_index, group = group, n = n)
    }

    # 39a.2  Equal-site means and effective read support --------------------
    # For a binomial precision diagnostic with equal site weights, the
    # depth of the mean is n_sites^2 / sum(1 / site depth). Use the worst
    # adult pool for the later high-depth sensitivity.
    depth <- matrix(NA_real_, nrow(g), 8L)
    errors <- list()
    for (offset in pools$offset) {
        sample <- raw[[1L + offset %/% 8L]][eligible, 1L + offset %% 8L, ]
        n <- sample[, 3] + sample[, 4]
        stopifnot(all(n > 0L))
        if (offset >= 8L) depth[, offset - 7L] <- count^2 / as.vector(rowsum(1 / n[use], bin[use]))
        for (j in 1:3) {
            mark <- paste0(c("M", "H", "T")[j], offset)
            pct <- 100 * sample[, j] / n
            measured <- as.vector(rowsum(pct[use], bin[use])) / count
            errors[[mark]] <- abs(measured - g[[mark]])
            for (side in names(assigned)) {
                selection <- assigned[[side]]
                means <- as.vector(rowsum(pct[selection$index], selection$group)) / selection$n
                column <- paste0(side, "_", mark)
                errors[[column]] <- abs(means - p[[column]])
            }
        }
    }
    maximum <- max(vapply(errors, max, numeric(1)))
    if (maximum >= .00002) stop("Unexpected discrepancy in ", ch, " of ", maximum, " points")
    measured <- g[, .(chrom, start, n)]
    measured[, effective_minimum := do.call(pmin, as.data.frame(depth))]
    support <- data.table(chrom = ch, common = length(positions), grid = nrow(g), n_GRID = sum(count),
        n_anchor = nrow(a), n_pairs = nrow(m), compared = sum(lengths(errors)), max_difference = maximum)
    print(support)
    saveRDS(list(data = measured, support = support, depth = depth, max_error = vapply(errors, max, numeric(1))),
            file.path(folder, paste0(ch, ".rds")))
    rm(sites, raw, d, errors)
}
records <- lapply(autosomes, function(ch) readRDS(file.path(folder, paste0(ch, ".rds"))))
depth <- rbindlist(lapply(records, "[[", "data"))
summary <- rbindlist(lapply(records, "[[", "support"))
stopifnot(all(depth$chrom == grid$chrom), all(depth$start == grid$start))
write_precise(summary, file.path(out, "dna_check.tsv"))
write_precise(depth, file.path(out, "depth.tsv.gz"))
cat("Saved", nrow(depth), "bin depths and", sum(summary$compared), "DNA checks in", out, "\n")
