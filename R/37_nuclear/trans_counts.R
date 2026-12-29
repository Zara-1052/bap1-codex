# 37_nuclear/trans_counts.R
# Count each interchromosomal contact at both endpoints. The source stores
# every pixel once in the upper triangle, including cis contacts on the diagonal.
source("32_promoters/cooler.R")

# Convert the per-bin fractions and a sample mask into weighted target
# columns. The final "all" column counts the eligible bins in each chromosome.
partner_basis <- function(grid, id) {
    good <- grid$chosen[, id]
    labels <- paste0("chr", 1:19)
    chromosome <- match(grid$bins$chrom, labels)
    stopifnot(all(!is.na(chromosome[good])))
    q <- cbind(grid$fraction, all = 1) * good
    incidence <- Matrix::sparseMatrix(i = which(good), j = chromosome[good], x = 1,
                                      dims = c(nrow(q), length(labels)))
    size <- as.matrix(Matrix::crossprod(incidence, q))
    rownames(size) <- labels
    stopifnot(all(size[, "all"] > 0))
    list(good = good, q = q, sparse = Matrix::Matrix(q, sparse = TRUE), code = chromosome,
         ids = lapply(seq_along(labels), function(k) which(chromosome == k)),
         incidence = incidence, size = size)
}

# Cis scores are auxiliary variables for same-gene tests in chapter 19.
# Drop the first two diagonals. A pair at 500 kb enters the second band.
cis_by_distance <- function(i, j, value, first, n_bins, resolution) {
    band <- findInterval((j - i) * resolution, c(500000, 2000000, 10000000)) + 1L
    result <- matrix(0, n_bins, 4)
    for (endpoint in list(i, j)) {
        key <- endpoint - first + 1L + n_bins * (band - 1L)
        total <- rowsum(value, key, reorder = FALSE)
        index <- as.integer(rownames(total))
        result[index] <- result[index] + total[, 1L]
    }
    result
}

# One chromosome against all later chromosomes. The sparse multiplication
# sums partner weights, including zeros for eligible unobserved pairs.
# Also keep the paired chromosome and panel totals for omission analyses.
# The default crossproduct is native R. A separate verification pass
# supplies the earlier BLAS evaluation order for the same matrix product.
trans_block <- function(i, j, value, k, basis, block_product = crossprod) {
    here <- basis$ids[[k]]
    x <- Matrix::sparseMatrix(i = i - here[1L] + 1L, j = j, x = value,
                              dims = c(length(here), nrow(basis$q)))
    stopifnot(length(x@x) == length(value))
    to <- as.matrix(x %*% basis$sparse)
    back <- as.matrix(Matrix::crossprod(x, basis$sparse[here, ]))
    by_partner <- as.matrix(x %*% basis$incidence)
    total <- as.vector(Matrix::crossprod(basis$incidence, back[, "all"]))
    occupied <- which(total > 0)
    stopifnot(!k %in% occupied)
    # Normalize each chromosome pair to mean one across its eligible
    # bin pairs. This denominator includes unobserved pairs.
    n <- basis$size[, "all"]
    factor <- numeric(length(n))
    factor[occupied] <- n[k] * n[occupied] / total[occupied]
    scale <- as.vector(basis$incidence %*% factor)
    back_oe <- back * scale
    # x is compressed by column. Apply the same scale to all entries
    # in a partner's column before summing over target regions.
    x@x <- x@x * rep(scale, diff(x@p))
    to_oe <- as.matrix(x %*% basis$sparse)
    # Retain the full two-panel matrix, even for overlapping panels.
    pair <- lapply(occupied, function(other) {
        rows <- basis$ids[[other]]
        block_product(basis$q[rows, ], back[rows, ])
    })
    list(to = to, back = back, to_oe = to_oe, back_oe = back_oe, by_partner = by_partner,
         occupied = occupied, pair = pair)
}

# Read a chromosome at a time. Every count must enter the total once,
# even when one endpoint is in a masked bin or non-autosomal sequence.
measure_contacts <- function(grid, id, basis, block_product = crossprod) {
    map <- open_cooler(grid$sources$file[match(id, grid$sources$sample)])
    on.exit(map$close())
    index <- cooler_index(map, grid$resolution)
    n <- nrow(grid$bins)
    g <- ncol(basis$q)
    groups <- colnames(basis$q)
    nc <- nrow(basis$size)
    count <- setNames(lapply(1:2, function(s) {
        list(observed = matrix(0, n, g), oe = matrix(0, n, g), marginals = matrix(0, n, nc),
             cis = matrix(0, n, 4L), block = array(0, c(nc, nc, g, g)))
    }), c("raw", "balanced"))
    weights <- list(raw = rep(1, n), balanced = grid$weights[, id])
    stopifnot(all(is.finite(weights$balanced[basis$good])), all(weights$balanced[basis$good] > 0))
    pixels <- total <- cis <- trans <- 0
    for (a in seq_along(index$chromosomes)) {
        first <- index$offsets[a] + 1L
        last <- index$offsets[a + 1L]
        edges <- read_pixels(map, index, first - 1L, last)
        i <- edges$a + 1L
        j <- edges$b + 1L
        same <- j <= last
        pixels <- pixels + length(i)
        total <- total + sum(edges$n)
        cis <- cis + sum(edges$n[same])
        trans <- trans + sum(edges$n[!same])
        k <- basis$code[first]
        if (is.na(k)) next
        keep <- basis$good[i] & basis$good[j]
        local <- which(keep & same & (j - i >= 2L))
        far <- which(keep & !same)
        if (!length(far)) stopifnot(!any(basis$good[seq_along(basis$good) > last]))
        for (label in names(weights)) {
            w <- weights[[label]]
            value <- edges$n[local] * w[i[local]] * w[j[local]]
            count[[label]]$cis[first:last, ] <- cis_by_distance(i[local], j[local], value,
                                                                first, last - first + 1L, grid$resolution)
            if (!length(far)) next
            value <- edges$n[far] * w[i[far]] * w[j[far]]
            p <- trans_block(i[far], j[far], value, k, basis, block_product)
            z <- count[[label]]
            z$observed[first:last, ] <- z$observed[first:last, ] + p$to
            z$observed <- z$observed + p$back
            z$oe[first:last, ] <- z$oe[first:last, ] + p$to_oe
            z$oe <- z$oe + p$back_oe
            z$marginals[first:last, ] <- z$marginals[first:last, ] + p$by_partner
            z$marginals[, k] <- z$marginals[, k] + p$back[, "all"]
            for (b in seq_along(p$occupied)) {
                other <- p$occupied[b]
                z$block[other, k, , ] <- p$pair[[b]]
                z$block[k, other, , ] <- t(p$pair[[b]])
            }
            count[[label]] <- z
        }
        cat(id, index$chromosomes[a], length(far), "retained upper trans pixels\n")
    }
    stopifnot(pixels == tail(index$first_pixel, 1L), total == index$total, cis + trans == total)
    if (reticulate::py_has_attr(map$attrs, "get")) {
        annotated <- reticulate::py_to_r(map$attrs$get("cis"))
        if (!is.null(annotated)) stopifnot(cis == annotated)
    }
    list(count = count, depth = list(sample = id, n = sum(basis$good), bin_size = grid$resolution,
                                    pixels = pixels, total = total, cis = cis, trans = trans))
}
