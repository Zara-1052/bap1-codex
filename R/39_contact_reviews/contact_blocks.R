# 39_contact_reviews/contact_blocks.R
# Count signal, then distinguish two expected totals in each chromosome
# block. The added "valid" column tests conservation at every step.
source("39_contact_reviews/pair_expectation.R")
source("32_promoters/cooler.R")
block_rows <- function(id, band, a, b, scheme, measures, total, possible) {
    totals <- do.call(cbind, measures)
    stopifnot(all(is.finite(totals)), min(totals) >= 0, all(abs(totals[nrow(totals), 1:3] - total)
                    <= 1e-7 + 2e-8 * total), totals[nrow(totals),4] == possible)
    data.table(sample = id, band, chr_a = a, chr_b = b, scheme, panel = panel_names,
          observed = totals[-nrow(totals),1], uniform = totals[-nrow(totals),2],
          conditional = totals[-nrow(totals),3], n_pairs = totals[-nrow(totals),4],
          universe_observed = total, universe_n_pairs = possible)
}

# Each local band preserves every exact offset and, separately, the
# observed total at each endpoint. Count an unordered pixel only once.
cis_block <- function(id, ch, scheme, band, left, right, value, region, panels, possible, coding) {
    n <- length(region)
    offset <- right - left
    lo <- cis_limits[[band]][1L]
    hi <- min(n, cis_limits[[band]][2L])
    use <- which(offset >= lo & offset < hi)
    i <- left[use]
    j <- right[use]
    v <- value[use]
    gap <- offset[use]
    total <- sum(v)
    labels <- coding$labels
    code <- coding$code[region]
    size <- nrow(labels)
    groups <- code[i] + size * (code[j] - 1L)
    matrix <- matrix(contact_totals(v,groups,size * size), size)
    observed <- colSums((matrix %*% labels) * labels)
    diagonal <- contact_totals(v, gap + 1L, n)
    endpoint <- contact_totals(v, i, n) + contact_totals(v, j, n)
    all <- possible[, "valid"]
    stopifnot(!any(diagonal[all == 0] > 0))
    baseline <- ifelse(all > 0, diagonal / all, 0)
    uniform <- drop(crossprod(baseline, possible))
    fit <- conditional_fit(diagonal, endpoint)
    opportunities <- diagonal_products(panels * fit$weight)
    stopifnot(max(abs(opportunities[possible == 0])) < 1e-7)
    opportunities[possible == 0] <- 0
    stopifnot(min(opportunities) >= -1e-7)
    conditional <- drop(crossprod(fit$theta, opportunities))
    distance <- seq.int(lo + 1L, hi)
    n_pairs <- colSums(possible[distance, , drop = FALSE])
    measures <- list(observed = observed, uniform = uniform, conditional = conditional, n_pairs = n_pairs)
    rows <- block_rows(id, band, ch, ch, scheme, measures, total, sum(all[distance]))
    log <- cbind(sample = id, chrom = ch, scheme = scheme, band = band, nonzero_diagonals = sum(diagonal > 0),
               nonzero_margins = sum(endpoint > 0), max_w = max(fit$weight), fit$diagnostic)
    list(rows = rows, log = log, fit = list(diagonal = diagonal, endpoint = endpoint,
        offset = fit$theta, weight = fit$weight))
}

# Compute contact categories to every later chromosome in the native
# Cooler order. Arrays are built in R column order. Each category table
# holds counts at eligible bins, including their implicit zero combinations.
trans_blocks <- function(id, scheme, arm, chromosome, chroms, x, y, value, sizes, coding) {
    labels <- coding$labels
    k <- nrow(labels)
    pixel <- coding$code[x] + k * (coding$code[y] - 1L) + k*k * (chromosome[y] - 1L)
    blocks <- array(contact_totals(value, pixel, k*k*length(chroms)), c(k,k,length(chroms)))
    partners <- which(seq_along(chroms) > arm & chroms %in% autosomes)
    if (!length(partners)) return(NULL)
    rbindlist(lapply(partners, function(b) {
        matrix <- blocks[, , b]
        measures <- trans_reference(matrix, labels, sizes[arm, ], sizes[b, ])
        block_rows(id, "trans", chroms[arm], chroms[b], scheme, measures,
                   sum(matrix), sum(sizes[arm, ]) * sum(sizes[b, ]))
    }))
}

# Return a per-library audit row. Save chromosome-level observations and
# the fitted cis factors for inspecting specific candidate contacts.
measure_library <- function(id, source, maps, targets, coding, support, folder) {
    row <- match(id, source$id)
    record <- source[row]
    stopifnot(digest::digest(file = record$path,algo = "sha256") == record$sha256)
    map <- open_cooler(record$path)
    on.exit(map$close())
    index <- cooler_index(map, 25000L)
    chroms <- index$chromosomes
    chromosome <- as.integer(cooler_values(map[["bins/chrom"]])) + 1L
    stopifnot(identical(maps$bins$chrom, chroms[chromosome]),
              all(maps$bins$start == cooler_values(map[["bins/start"]])),
              all(maps$bins$end == cooler_values(map[["bins/end"]])))
    weight <- maps$weights[, id]
    good <- targets[, "valid"]
    stopifnot(all(is.finite(weight[good])), min(weight[good]) > 0)
    sizes <- matrix(tabulate(chromosome[good] + (coding$code[good] - 1L) * length(chroms),
                     length(chroms) * nrow(coding$labels)), nrow = length(chroms))
    stopifnot(all(rowSums(sizes) == tabulate(chromosome[good], length(chroms))))
    n_pixels <- total <- cis_total <- 0
    blocks <- fits <- factors <- list()
    for (arm in seq_along(chroms)) {
        ch <- chroms[arm]
        begin <- index$offsets[arm]
        end <- index$offsets[arm + 1L]
        pixel <- read_pixels(map, index, begin, end)
        n_pixels <- n_pixels + length(pixel$n)
        total <- total + sum(pixel$n)
        cis_total <- cis_total + sum(pixel$n[pixel$b < end])
        if (!ch %in% autosomes) next
        valid <- good[pixel$a + 1L] & good[pixel$b + 1L]
        cis <- which(valid & pixel$b < end & pixel$b - pixel$a >= 4L)
        trans <- which(valid & pixel$b >= end)
        ix <- pixel$a[cis] + 1L
        iy <- pixel$b[cis] + 1L
        raw <- as.numeric(pixel$n[cis])
        a <- pixel$a[trans] + 1L
        b <- pixel$b[trans] + 1L
        distal <- as.numeric(pixel$n[trans])
        rm(pixel, valid, cis, trans)
        region <- seq.int(begin + 1L, end)
        panel <- targets[region, , drop = FALSE]
        possible <- pair_counts_by_offset(panel)
        for (scheme in c("balanced","raw")) {
            local <- if (scheme == "balanced") raw * weight[ix] * weight[iy] else raw
            external <- if (scheme == "balanced") distal * weight[a] * weight[b] else distal
            for (band in names(cis_limits)) {
                result <- cis_block(id, ch, scheme, band, ix - begin, iy - begin, local,
                                     region, panel, possible, coding)
                key <- paste(ch, scheme, band, sep = "_")
                blocks[[key]] <- result$rows
                fits[[key]] <- result$log
                factors[[key]] <- result$fit
            }
            blocks[[paste(ch,scheme,"trans",sep="_")]] <- trans_blocks(id, scheme, arm, chromosome,
                  chroms, a, b, external, sizes, coding)
        }
        cat("Measured",id,ch,"from",length(raw),"cis and",length(distal),"trans nonzero pixels\n")
    }
    counts <- rbindlist(blocks)
    diagnostics <- rbindlist(fits)
    stopifnot(n_pixels == record$pixels, total == record$total, total == index$total,
               nrow(counts) == (171 + 3 * 19) * 2L * length(panel_names), nrow(diagnostics) == 114L)
    observed <- counts[, .(n = sum(n_pairs)), by = .(panel, band, scheme)]
    checked <- support[observed, on = .(panel,band)]
    stopifnot(all(checked$n == checked$pairs))
    write_precise(counts, file.path(folder,paste0(id,"_blocks.tsv.gz")))
    write_precise(diagnostics, file.path(folder,paste0(id,"_fits.tsv")))
    saveRDS(factors, file.path(folder,paste0(id,"_cis.rds")))
    audit <- data.table(sample = id, nnz = n_pixels, count = total, cis = cis_total,
          margins_max = max(diagnostics$worst), fits = nrow(diagnostics), iter_max = max(diagnostics$iters))
    write_precise(audit, file.path(folder,paste0(id,"_verify.tsv")))
    cat("Saved",id,"after",nrow(diagnostics),"fits\n")
    audit
}
