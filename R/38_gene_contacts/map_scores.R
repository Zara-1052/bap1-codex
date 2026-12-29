# 38_gene_contacts/map_scores.R
# Nearby contact comparisons on one chromosome, one library at a time.
source("38_gene_contacts/sites.R")
source("32_promoters/cooler.R")
source("shared/precision.R")
arms <- c("center", "same", "other")
controls <- paste0(rep(c("P13", "adult"), each = 3), "_ctrl_M", rep(1:3, 2))
mutants <- sub("ctrl", "mut", controls)

# Every candidate has 20–500 kb center separation. A 3 by 3 neighborhood
# extends this support by two bins on either side. Include all eligible
# chromosome pairs, including zeros, in each raw and balanced expectation.
distance_curve <- function(raw, weight, valid, min_lag = 2L, max_lag = 102L) {
    stopifnot(all(dim(raw) == c(length(valid), 417L)), is.integer(raw),
              all(weight[valid] > 0), all(is.finite(weight[valid])))
    rows <- list()
    for (lag in min_lag:max_lag) {
        left <- seq_len(nrow(raw) - lag)
        keep <- valid[left] & valid[left + lag]
        left <- left[keep]
        observed <- raw[left, lag + 1L]
        balanced <- observed * weight[left] * weight[left + lag]
        rows[[as.character(lag)]] <- data.table(lag5 = lag, pairs = length(left), sum = sum(observed),
            ice_avg = mean(balanced), raw_avg = mean(observed))
    }
    curve <- rbindlist(rows)
    stopifnot(all(curve$ice_avg > 0), all(curve$raw_avg > 0))
    curve
}

# Observed/expected is calculated before averaging the nine pixels. Move
# both axes independently. A missing pixel in the sparse matrix has zero
# reads, so it remains part of the fixed 9-pixel denominator.
contact_scores <- function(raw, weight, valid, triplets, curve, sample) {
    i <- as.matrix(triplets[, ..arms]) + 1L
    stopifnot(all(valid[i]), all(valid[i - 1L]), all(valid[i + 1L]))
    center <- i[, 1]
    partner <- i[, 2:3, drop = FALSE]
    offset <- abs(center - partner)
    stopifnot(min(offset) >= 4L, max(offset) <= 100L)
    area <- matrix(0, length(center), 4L)
    for (dx in -1:1) for (dy in -1:1) {
        x <- center + dx
        y <- partner + dy
        distance <- as.vector(abs(x - y))
        smaller <- as.vector(pmin(x, y))
        obs <- raw[cbind(smaller, distance + 1L)]
        ice <- obs * weight[x] * weight[y]
        lag <- match(distance, curve$lag5)
        value <- cbind(matrix(ice / curve$ice_avg[lag], ncol = 2L),
                       matrix(obs / curve$raw_avg[lag], ncol = 2L))
        area <- area + value / 9
        if (dx == 0L && dy == 0L) single <- value
    }
    measurements <- cbind(area, single)
    stopifnot(all(is.finite(measurements)), min(measurements) >= 0)
    colnames(measurements) <- paste(sample, rep(c("ice", "raw"), each = 2, times = 2),
        rep(c("area", "one"), each = 4), rep(c("same", "other"), times = 4), sep = "_")
    as.data.table(measurements)
}

# At two sampled triplets, recover the same 3 by 3 squares directly from
# HDF5. The original random engine selects the rows. The lookup, missing
# pixel handling, normalization and comparison are all performed here.
check_raw_patch <- function(path, ch, id, examples, locations, raw, weight, curve, scores) {
    h <- open_cooler(path)
    on.exit(h$close())
    chr_ids <- cooler_values(h[["chroms/name"]]$asstr())
    offset <- cooler_values(h[["indexes/chrom_offset"]])[match(ch, chr_ids)]
    records <- checks <- list()
    for (row in examples) for (side in c("same", "other")) {
        center <- locations$center[row]
        target <- locations[[side]][row]
        patch <- CJ(x = center + (-1:1), y = target + (-1:1))
        patch[, left := pmin(x, y)]
        patch[, right := pmax(x, y)]
        patch[, lag := right - left]
        blocks <- unique(patch$left)
        for (bin in blocks) {
            interval <- cooler_values(h[["indexes/bin1_offset"]], offset + bin, offset + bin + 2L)
            bin2 <- cooler_values(h[["pixels/bin2_id"]], interval[1], interval[2]) - offset
            counts <- cooler_values(h[["pixels/count"]], interval[1], interval[2])
            patch[left == bin, obs := counts[match(right, bin2)]]
        }
        patch[is.na(obs), obs := 0]
        stopifnot(all(patch$obs == raw[cbind(patch$left + 1L, patch$lag + 1L)]))
        curve_index <- match(patch$lag, curve$lag5)
        ice_value <- patch$obs * weight[patch$left + 1L] * weight[patch$right + 1L] / curve$ice_avg[curve_index]
        raw_value <- patch$obs / curve$raw_avg[curve_index]
        key <- paste(row, side)
        computed <- c(ice = mean(ice_value), raw = mean(raw_value))
        summary <- scores[row, paste(id, c("ice", "raw"), "area", side, sep = "_"), with = FALSE]
        stopifnot(max(abs(computed - unlist(summary))) <= 1e-12 + 1e-12 * max(computed))
        records[[key]] <- data.table(chrom = ch, sample = id, center = center, bin = target,
            arm = side, ice = computed["ice"], raw = computed["raw"])
        checks[[key]] <- cbind(chrom = ch, sample = id, row = row, arm = side, patch,
            ice_score = ice_value, raw_score = raw_value)
    }
    list(summary = rbindlist(records), pixels = rbindlist(checks))
}
