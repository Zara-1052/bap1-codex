# 38_gene_contacts/section_38m2_direct_mirrors.R
# Do the matched CpGs and their raw counts recover each mirrored estimate?
# Unit  an anchor, its same-gene positions and its matched neighboring positions
# Inputs  38m1 coordinates, 38l1 independently checked spans and 01 count arrays
# Outputs  tables/direct_mirror.rds, mirror_checks.tsv and mirror_counts/
# Working directory  research/R. Rscript 38_gene_contacts/section_38m2_direct_mirrors.R

source("38_gene_contacts/sites.R")
source("shared/precision.R")
out <- gene_table_dir
folder <- file.path(out, "mirror_counts")
dir.create(folder, showWarnings = FALSE)
regions <- readRDS(file.path(out, "mirror_regions.rds"))
anchors <- fread(file.path(out, "mirror_anchors.tsv.gz"))
pairs <- fread(file.path(out, "mirror_pairs.tsv.gz"))
spans <- readRDS(file.path(out, "reviewed_spans.rds"))
minimum_radius <- 5000
maximum_radius <- 500000

# 38m.4  Check the three positions independently of the site labels ---------
# Every interval of a gene or peak has a zero-based inclusive start.
# At the anchor all measured sites in the intersection must be present.
check_geometry <- function(p, anchor, same, other, positions, g, h, gains) {
    stopifnot(g$keep, h$keep, g$chrom == p$chrom, h$chrom == p$chrom, g$row_id != h$row_id)
    start <- max(g$start, p$start)
    end <- min(g$end, p$end)
    bounds <- site_bounds(positions, start, end)
    expected <- positions[(bounds$left + 1L):bounds$right]
    stopifnot(identical(anchor, expected), length(anchor) == p$n_anchor,
              length(same) == p$n_pairs, length(other) == p$n_pairs)
    center <- sum(anchor) / length(anchor)
    error <- abs((same - center) + (other - center))
    distal <- c(same, other)
    radii <- abs(distal - center)
    stopifnot(max(error) <= 100.000001, abs(center - p$center) < 1e-8,
              min(radii) >= max(minimum_radius, max(abs(anchor - center)) + 1000),
              max(radii) <= maximum_radius, all((same - center) * (other - center) < 0),
              all(same >= g$start & same < g$end), all(other >= h$start & other < h$end),
              all(abs(same - g$tss) > 2000), all(abs(other - h$tss) > 2000))
    # Boolean membership check, independent of the original Up flag.
    nearby <- gains[end > min(distal) & start <= max(distal)]
    for (j in seq_len(nrow(nearby))) {
        if (any(distal >= nearby$start[j] & distal < nearby$end[j])) stop("Matched site in gain ", p$peak)
    }
    data.table(chrom = p$chrom, peak = p$peak, n_peak = length(anchor), n_pairs = length(same),
               mean_error = mean(error), max_error = max(error))
}

# 38m.5  Recalculate all 144 DNA means from integer counts at each peak -----
# Preserve full precision at the site level. Reselecting a different set of
# positions here would confound any comparison of rounding conventions.
by_chr <- checks <- list()
for (ch in autosomes) {
    calls <- common_calls(ch)
    d <- copy(regions[chrom == ch])
    u <- anchors[chrom == ch]
    v <- pairs[chrom == ch]
    gains <- spans$peaks[chrom == ch & keep == TRUE & Annotation == "K119ub_Up"]
    stopifnot(all(d$peak %in% gains$row_id))
    a <- split(u$anchor, u$peak)
    s <- split(v$same, v$peak)
    o <- split(v$neighbor, v$peak)
    qc <- list()
    for (j in seq_len(nrow(d))) {
        p <- d[j]
        id <- as.character(p$peak)
        g <- spans$genes[row_id == p$focal]
        h <- spans$genes[row_id == p$other]
        qc[[id]] <- check_geometry(p, a[[id]], s[[id]], o[[id]], calls$pos, g, h, gains)
    }
    qc <- rbindlist(qc)
    discrepancy <- rep(0, nrow(d))
    for (label in c("anchor", "same", "neighbor")) {
        target <- switch(label, anchor = u, same = v, neighbor = v)
        idx <- match(target[[label]], calls$pos)
        stopifnot(!anyNA(idx))
        group <- match(target$peak, d$peak)
        stopifnot(!anyNA(group))
        n <- tabulate(group, nbins = nrow(d))
        for (mark in c("M", "H", "T")) {
            x <- 100 * calls$counts[idx, , mark] / calls$depth[idx, ]
            means <- rowsum(x, group) / n
            columns <- paste0(label, "_", mark, 0:15)
            previous <- as.matrix(d[, ..columns])
            discrepancy <- pmax(discrepancy, apply(abs(means - previous), 1, max))
            d[, (columns) := as.data.table(means)]
        }
    }
    stopifnot(max(discrepancy) < 1e-5)
    qc[, max_diff := discrepancy]
    checks[[ch]] <- qc
    by_chr[[ch]] <- d
    saveRDS(list(measured = d, checks = qc), file.path(folder, paste0(ch, ".rds")))
    cat(ch, nrow(d), "peaks, maximum difference from float32 sites", max(discrepancy), "\n")
    rm(calls)
}
measured <- rbindlist(by_chr)[order(chrom, start)]
stopifnot(identical(measured$peak, regions$peak))
saveRDS(measured, file.path(out, "direct_mirror.rds"))
write_precise(rbindlist(checks), file.path(out, "mirror_checks.tsv"))
cat("Saved", nrow(measured), "directly measured mirror comparisons in", out, "\n")
