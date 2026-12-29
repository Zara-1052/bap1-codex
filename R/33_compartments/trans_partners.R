# 33_compartments/trans_partners.R
# Decode the native 100 kb masks. These comparisons use each file's
# unscaled multiplicative weight. A zero pixel stays in the denominator.
source("32_promoters/cooler.R")
source("32_promoters/contact_intervals.R")
trans_key <- c("chrom", "b100")
trans_grid <- function(map, sizes) {
    index <- cooler_index(map, 100000L)
    stopifnot(all(index$lengths[match(autosomes, index$chromosomes)] == sizes[autosomes]))
    native <- map[["bins/weight"]]
    stopifnot(isTRUE(reticulate::py_to_r(native$attrs[["converged"]])),
              !isTRUE(reticulate::py_to_r(native$attrs[["divisive_weights"]])))
    weights <- cooler_values(native)
    if ("KR" %in% unlist(reticulate::py_to_r(reticulate::import_builtins(convert = FALSE)$list(map[["bins"]]$keys())))) {
        stopifnot(identical(cooler_values(map[["bins/KR"]]), weights))
    }
    d <- data.table(chrom = index$chromosomes[cooler_values(map[["bins/chrom"]]) + 1L],
               start = cooler_values(map[["bins/start"]]), end = cooler_values(map[["bins/end"]]), weight = weights)
    d[, b100 := start %/% 100000L]
    stopifnot(all(d$start %% 100000L == 0), !anyDuplicated(d, by = trans_key))
    d
}

# Attach reference membership to the bin rows in this particular Cooler.
# The historical Figure 4I uses every finite autosomal bin as a source.
# The two subsequent comparisons require a common source and target set.
partner_classes <- function(bins, panel, original) {
    location <- panel[bins, on = trans_key, which = TRUE]
    eligible <- !is.na(location) | original
    eligible <- eligible & is.finite(bins$weight) & bins$chrom %in% autosomes
    names <- if (original) "A" else c("A", "B", "active", "depleted")
    targets <- c(list(all = eligible), setNames(lapply(names, function(label) {
        eligible & !is.na(location) & panel[[label]][location]
    }), names))
    code <- match(bins$chrom, autosomes)
    counts <- vapply(targets, function(t) tabulate(code[t], 19L), integer(19))
    stopifnot(all(counts > 0), all(eligible == targets$all))
    list(good = eligible, classes = targets, counts = counts, chromosome = code)
}

# One column per eligible target class, one row per source bin and partner
# chromosome. Accumulate both endpoints of each upper-triangle observation.
# Within each contiguous 2.5 million pixel chunk, keep source-file order.
trans_counts <- function(map, bins, partners, original, chunk = 2500000L) {
    index <- cooler_index(map, 100000L)
    n <- nrow(bins)
    code <- partners$chromosome
    targets <- partners$classes
    valid <- partners$good
    labels <- if (original) "balanced" else c("balanced", "raw")
    sums <- array(0, c(n * 19L, length(labels), length(targets)),
                  dimnames = list(NULL, labels, names(targets)))
    total <- included <- 0
    pixels <- tail(index$first_pixel, 1L)
    for (lo in seq(0, pixels - 1, by = chunk)) {
        hi <- min(lo + chunk, pixels)
        a <- as.integer(cooler_values(map[["pixels/bin1_id"]], lo, hi)) + 1L
        b <- as.integer(cooler_values(map[["pixels/bin2_id"]], lo, hi)) + 1L
        count <- as.numeric(cooler_values(map[["pixels/count"]], lo, hi))
        stopifnot(length(a) == hi - lo, all(a <= b), all(count > 0))
        total <- total + sum(count)
        use <- which(valid[a] & valid[b] & code[a] != code[b])
        if (!length(use)) next
        a <- a[use]
        b <- b[use]
        raw <- count[use]
        included <- included + sum(raw)
        balanced <- raw * bins$weight[a] * bins$weight[b]
        for (reverse in c(FALSE, TRUE)) {
            i <- if (reverse) b else a
            j <- if (reverse) a else b
            cell <- i + n * (code[j] - 1L)
            for (k in seq_along(targets)) {
                hit <- which(targets[[k]][j])
                if (!length(hit)) next
                observations <- if (original) balanced[hit] else cbind(balanced[hit], raw[hit])
                add <- rowsum(observations, cell[hit], reorder = FALSE)
                rows <- as.integer(rownames(add))
                sums[rows, , k] <- sums[rows, , k] + add
            }
        }
    }
    stopifnot(total == index$total)
    if (!original) stopifnot(sum(sums[, "raw", "all"]) == 2 * included)
    list(counts = sums, total = total, included = included, pixels = pixels)
}

# Each pair of chromosomes has its own exposure. Pair means account for
# zero pixels through the total number of eligible bins on both sides.
partner_scores <- function(bins, partners, totals, original) {
    good <- partners$good
    code <- partners$chromosome
    sizes <- partners$counts
    counts <- totals$counts
    result <- bins[good, ..trans_key]
    exposure <- list()
    for (scheme in dimnames(counts)[[2]]) {
        all <- matrix(counts[, scheme, "all"], ncol = 19L)
        sums <- rowsum(all[good, ], code[good])
        stopifnot(all(abs(sums - t(sums)) <= 1e-6 + 1e-8 * abs(sums)))
        expected <- sums / outer(sizes[, "all"], sizes[, "all"])
        diag(expected) <- 1
        stopifnot(min(expected) > 0)
        exposure[[scheme]] <- expected
        for (label in colnames(sizes)) {
            observed <- matrix(counts[, scheme, label], ncol = 19L)[good, ]
            ratio <- observed / expected[code[good], ]
            # The source chromosome contributes zero. Give each of the 18
            # remaining chromosomes equal weight, whatever its class size.
            value <- rowSums(sweep(ratio, 2L, sizes[, label], "/")) / 18
            if (label == "all") stopifnot(abs(mean(value) - 1) <= 1e-7)
            result[, (paste(scheme, label, sep = "_")) := value]
        }
        if (original) next
        for (contrast in list(c("A", "B"), c("active", "depleted"))) {
            a <- result[[paste(scheme, contrast[1], sep = "_")]]
            b <- result[[paste(scheme, contrast[2], sep = "_")]]
            stopifnot(min(a) > 0, min(b) > 0)
            name <- paste0(scheme, "_", contrast[1], "over", contrast[2])
            result[, (name) := log2(a / b)]
        }
    }
    list(scores = result, expected = exposure)
}
score_library <- function(file, sizes, reference, original = FALSE) {
    map <- open_cooler(file)
    on.exit(map$close())
    bins <- trans_grid(map, sizes)
    partners <- partner_classes(bins, reference, original)
    totals <- trans_counts(map, bins, partners, original)
    result <- partner_scores(bins, partners, totals, original)
    result$counts <- partners$counts
    result$summary <- data.table(pixels = totals$pixels, total = totals$total, included = totals$included,
               valid = sum(partners$good), file = file, bytes = file.size(file))
    result
}
