# 38_gene_contacts/integer_arms.R
# Independent comparison from integer measurements. These helpers do
# not read the rounded 38a site table or the arm assignments in 38k.
source("38_gene_contacts/sites.R")

# Recompute regional sums, including intervals that failed to enter the
# original tests. This stage uses mean adult depth ≥10 before any masking.
test_regional_counts <- function(pos, adult, depth, regions) {
    keep <- rowMeans(depth) >= 10
    counted <- pos[keep]
    limits <- site_bounds(counted, regions$start, regions$end)
    stopifnot(all(limits$n == regions$corrected_sites))
    ids <- dimnames(adult)[[2]]
    labels <- c("mc", "hmc", "modc", "total_c")
    for (j in seq_along(ids)) for (k in seq_along(labels)) {
        source <- if (k == 4L) depth[, j] else adult[, j, k]
        cumulative <- c(0, cumsum(source[keep]))
        observed <- cumulative[limits$right + 1L] - cumulative[limits$left + 1L]
        expected <- regions[[paste(ids[j], labels[k], sep = "_")]]
        failure <- which(observed != expected)
        if (length(failure)) {
            print(regions[failure[1], .(chrom, start, end, row_id)])
            stop("Interval mismatch in ", ids[j], " for ", labels[k])
        }
    }
    denominators <- as.matrix(regions[, paste0(ids, "_total_c"), with = FALSE])
    stopifnot(all((rowSums(denominators > 0L) == 8L) == regions$eligible))
}

# Recover the common sites and eight direct per-pool percentages at each
# age. Keep all adult read counts required for read-weighted comparisons.
review_sites <- function(ch, genes, peaks, ub, atac, pools) {
    reference <- read_sites(ch)
    pos <- reference$pos
    adult <- read_counts("adult", ch)
    young <- read_counts("P12", ch)
    stopifnot(identical(dimnames(adult)[[2]], pools[stage == "adult", sample_id]),
              identical(dimnames(young)[[2]], pools[stage == "P12", sample_id]))
    depth <- adult[, , 3] + adult[, , 4]
    early_depth <- young[, , 3] + young[, , 4]
    combined <- rowSums(depth == 0L) + rowSums(early_depth == 0L) == 0L
    joint <- combined & reference$common
    support <- data.table(chrom = ch, reference = length(pos), old_only = sum(reference$common & !combined),
                          new_only = sum(!reference$common & combined), joint = sum(joint))
    test_regional_counts(pos, adult, depth, rbindlist(list(genes, peaks), fill = TRUE))
    # Check disjoint spans from the other end. The first exclusive end
    # above a site must also have a start at or below it.
    solo <- genes[keep == TRUE][order(start)]
    stopifnot(all(head(solo$end, -1L) <= tail(solo$start, -1L)))
    next_end <- findInterval(pos, solo$end) + 1L
    i <- which(joint & next_end <= nrow(solo) & pos >= solo$start[next_end])
    idx <- next_end[i]
    p <- pos[i]
    gain <- in_intervals(p, peaks[keep == TRUE & Annotation == "K119ub_Up"])
    invariant <- in_intervals(p, peaks[keep == TRUE & Annotation == "K119ub_Invariant"])
    all_gain <- in_intervals(p, ub[direction == "gain"])
    active <- in_intervals(p, atac[clean == TRUE])
    stopifnot(all(!gain | all_gain), !any(gain & invariant))
    qc <- data.table(genes = nrow(genes), peaks = nrow(peaks), chrom = ch, common_CpGs = sum(joint),
        solo_genes = nrow(solo), within = sum(gain), extra = sum(all_gain & !gain))
    meta <- data.table(pos = p, gene = solo$row_id[idx], gain, invariant, all_gain, active,
        body = abs(p - solo$tss[idx]) > 2000L, covered = rowSums(depth[i, ] < 5L) == 0L)
    values <- list()
    for (k in 1:3) {
        mark <- c("M", "H", "T")[k]
        values[[mark]] <- 100 * adult[i, , k] / depth[i, ]
        values[[paste0("P", mark)]] <- 100 * young[i, , k] / early_depth[i, ]
    }
    observed <- adult[i, , 1:4]
    observed[, , 4] <- depth[i, ]
    list(meta = meta, values = values, raw = observed, support = support, qc = qc)
}

# Keep the same membership as the original single-precision screen but
# use full-precision site values for the weights and reported outcomes.
match_controls <- function(values, batch) {
    sample_ids <- c(batch, batch + 2L)
    binned <- function(key, width) {
        source <- float32(values[[key]][, sample_ids])
        value <- float32((source[, 1] + source[, 2]) / 2)
        pmin(floor(value / width), 100 / width - 1L)
    }
    total <- binned("T", 5)
    hydroxy <- binned("H", 5)
    young <- binned("PT", 10)
    list(T = total, TH = 20 * total + hydroxy, THearly = 200 * total + 10 * hydroxy + young)
}

# Return the selected sites and their exact arm weights, including zero
# mass for an unmatched stratum. Minimum read counts in the review were
# based on the unweighted arms, including positions with zero matched mass.
direct_weights <- function(meta, gain, eligible, bins = NULL) {
    matched <- !is.null(bins)
    if (!matched) bins <- rep(0L, nrow(meta))
    i <- which(eligible)
    d <- data.table(site = i, gene = meta$gene[i], inside = gain[i], bin = bins[i])
    d[, count := .N, by = .(gene, bin, inside)]
    # The smaller number of CpGs in a bin is the mass given to either arm.
    common <- d[, .(mass = min(sum(inside), sum(!inside))), by = .(gene, bin)]
    common[, total := sum(mass), by = gene]
    d <- d[gene %in% common[total >= 10L, gene]]
    d[common, on = .(gene, bin), c("mass", "total") := .(i.mass, i.total)]
    if (matched) {
        d[, weight := mass / (total * count)]
        d[, support := total]
    } else {
        d[, weight := 1 / count]
        d[, support := count]
    }
    stopifnot(all(abs(d[, sum(weight), by = .(gene, inside)]$V1 - 1) < 1e-10))
    d
}

# Combine site percentages directly. No call to the grouped rounding
# routine is needed. The separate read-weighted columns pool counts first.
direct_arm_means <- function(records, weights, genes, label, fold) {
    group <- weights$gene * 2L + as.integer(!weights$inside)
    index <- match(sort(unique(group)), group)
    assigned <- genes[match(weights$gene[index], row_id)]
    keys <- data.table(chrom = assigned$chrom, gene_id = assigned$gene_id, gene = assigned$row_id,
        strand = assigned$strand, test = label, fold = fold, arm = ifelse(weights$inside[index], "inside", "rest"),
        sites = weights$support[index])
    i <- weights$site
    w <- weights$weight
    scores <- list()
    for (mark in c("M", "H", "T", "PM", "PH", "PT")) {
        values <- rowsum(records$values[[mark]][i, ] * w, group)
        colnames(values) <- paste0(mark, 0:7)
        scores[[mark]] <- values
    }
    reads <- lapply(1:4, function(k) rowsum(records$raw[i, , k], group))
    typed <- reads[[1]] + reads[[2]]
    qc <- data.table(min_typed = do.call(pmin, as.data.frame(typed)),
        min_reads = do.call(pmin, as.data.frame(reads[[4]])),
        effective_sites = 1 / as.vector(rowsum(w * w, group)))
    result <- cbind(keys, as.data.table(do.call(cbind, scores)), qc)
    if (label == "all") {
        for (k in 1:3) {
            measure <- 100 * reads[[k]] / reads[[4]]
            colnames(measure) <- paste0("read_", c("M", "H", "T")[k], 0:7)
            result <- cbind(result, as.data.table(measure))
        }
    }
    result
}
