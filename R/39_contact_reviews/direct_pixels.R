# 39_contact_reviews/direct_pixels.R
# Independent contact extraction for the partner review. Keep the
# chromosome on the row axis and genomic separation on the column axis.
source("32_promoters/cooler.R")

# Read every cis pixel using row pointers for the first endpoint.
# Return both marginals, plus an integer matrix of distances 0 through
# 102 bins. The zero-initialized cells are unobserved contact counts.
direct_diagonals <- function(map, index, ch, divisor, block = 4096L) {
    k <- match(ch, index$chromosomes)
    start <- index$offsets[k]
    end <- index$offsets[k + 1L]
    n <- end - start
    pointers <- index$first_pixel[(start + 1L):(end + 1L)]
    stopifnot(length(divisor) == n, all(cooler_values(map[["bins/start"]], start, end) == (seq_len(n) - 1L) * 5000L))
    raw <- matrix(0L, n, 103L)
    depth <- raw_sum <- balanced_sum <- numeric(n)
    good <- is.finite(divisor) & divisor > 0
    for (lo in seq(1L, n, by = block)) {
        hi <- min(n, lo + block - 1L)
        bounds <- pointers[lo:(hi + 1L)]
        first <- rep(lo:hi, diff(bounds))
        second <- as.integer(cooler_values(map[["pixels/bin2_id"]], bounds[1], tail(bounds, 1))) - start + 1L
        counts <- as.integer(cooler_values(map[["pixels/count"]], bounds[1], tail(bounds, 1)))
        stopifnot(length(first) == length(second), all(counts > 0), all(first <= second))
        cis <- second <= n & second >= first + 2L
        a <- first[cis]
        b <- second[cis]
        count <- counts[cis]
        distance <- b - a
        short <- distance <= 102L
        raw[cbind(a[short], distance[short] + 1L)] <- count[short]
        usable <- good[a] & good[b]
        divided <- count[usable] / (divisor[a[usable]] * divisor[b[usable]])
        for (axis in list(a, b)) {
            # The eligibility depth excludes both ends of all <20 kb
            # contacts. The marginal CV test starts at 10 kb instead.
            totals <- rowsum(count[distance >= 4L], axis[distance >= 4L], reorder = FALSE)
            i <- as.integer(rownames(totals))
            depth[i] <- depth[i] + totals[, 1]
            weighted <- rowsum(cbind(count[usable], divided), axis[usable], reorder = FALSE)
            i <- as.integer(rownames(weighted))
            raw_sum[i] <- raw_sum[i] + weighted[, 1]
            balanced_sum[i] <- balanced_sum[i] + weighted[, 2]
        }
    }
    cv <- function(y) sqrt(mean((y - mean(y))^2)) / mean(y)
    cv_raw <- cv(raw_sum[good])
    cv_ice <- cv(balanced_sum[good])
    stopifnot(cv_ice < .01, cv_ice < cv_raw)
    list(counts = raw, depth = depth, cv_raw = cv_raw, cv_ice = cv_ice)
}

# Cross-correlating the binary support vector gives the number of legal
# pairs at every separation. Zero padding avoids circular wraparound.
normalize_diagonals <- function(raw, divisor, valid) {
    n <- nrow(raw)
    padded <- c(as.numeric(valid), numeric(2^ceiling(log2(2 * n)) - n))
    transform <- fft(padded)
    pairs <- round(Re(fft(transform * Conj(transform), inverse = TRUE))[1:103] / length(padded))
    ice <- naive <- matrix(0, nrow(raw), ncol(raw))
    curve <- list()
    for (lag in 2:102) {
        i <- which(head(valid, -lag) & tail(valid, -lag))
        stopifnot(length(i) == pairs[lag + 1L], length(i) > 0)
        measured <- raw[i, lag + 1L]
        balanced <- measured / (divisor[i] * divisor[i + lag])
        raw_mean <- sum(measured) / length(i)
        ice_mean <- sum(balanced) / length(i)
        stopifnot(raw_mean > 0, ice_mean > 0)
        naive[i, lag + 1L] <- measured / raw_mean
        ice[i, lag + 1L] <- balanced / ice_mean
        curve[[as.character(lag)]] <- data.table(lag5 = lag, pairs = length(i), ice_avg = ice_mean, raw_avg = raw_mean)
    }
    list(ice = ice, raw = naive, curve = rbindlist(curve))
}

# The old implementation first smoothed along the offset axis. Moving
# down one row decreases the lag by one for a fixed distal coordinate.
score_diagonals <- function(q, center, partner) {
    lag <- abs(center - partner)
    row <- pmin(center, partner) + 1L
    stopifnot(min(lag) >= 4L, max(lag) <= 100L)
    three <- function(x, i, j) {
        (x[cbind(i, j)] + x[cbind(i, j + 1L)] + x[cbind(i, j + 2L)]) / 3
    }
    patch <- function(x) {
        (three(x, row - 1L, lag + 1L) + three(x, row, lag) + three(x, row + 1L, lag - 1L)) / 3
    }
    cbind(ice_area = patch(q$ice), raw_area = patch(q$raw),
          ice_one = q$ice[cbind(row, lag + 1L)], raw_one = q$raw[cbind(row, lag + 1L)])
}

# Fill all full 5 kb bins of each coding span. Find the *outside*
# neighbor first and reflect it to obtain the proposed same-gene partner.
rebuild_triplets <- function(genes, site, safe, bin_bp = 5000L) {
    n <- length(safe)
    gene <- rep(-1L, n)
    whole <- logical(n)
    lo <- ceiling((genes$start + 2001L * (genes$strand == "+")) / bin_bp)
    hi <- floor((genes$end - 2001L * (genes$strand == "-")) / bin_bp)
    for (k in which(hi > lo)) {
        i <- (lo[k] + 1L):hi[k]
        stopifnot(all(gene[i] == -1L))
        gene[i] <- genes$row_id[k]
        if (length(i) >= 3L) whole[i[-c(1L, length(i))]] <- TRUE
    }
    index <- site$pos %/% bin_bp + 1L
    counts <- tabulate(index, nbins = n)
    positive <- rep(TRUE, n)
    for (j in 8:15) {
        typed <- site[[paste0("M", j)]] + site[[paste0("H", j)]]
        positive <- positive & tabulate(index[typed > 0], nbins = n) > 0L
    }
    use <- gene >= 0 & counts >= 10L & positive & safe
    eligible <- which(use)
    locations <- lapply(c(-(4:100), 4:100), function(delta) {
        alt <- eligible + delta
        same <- eligible - delta
        inside <- alt > 0L & alt <= n & same > 0L & same <= n
        c <- eligible[inside]
        a <- alt[inside]
        s <- same[inside]
        keep <- use[a] & gene[a] != gene[c] & use[s] & gene[s] == gene[c]
        data.table(center = c[keep] - 1L, same = s[keep] - 1L, other = a[keep] - 1L,
            focal = gene[c[keep]], partner = gene[a[keep]], inside15 = whole[c[keep]] & whole[s[keep]] & whole[a[keep]])
    })
    t <- rbindlist(locations)[order(center, other)]
    list(table = t, used = use, n = counts, genes = gene, whole = whole)
}
