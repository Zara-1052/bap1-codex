# 38_gene_contacts/review_scale.R
# A second derivation of gene contrasts and limits. These functions
# deliberately avoid the primary ranking, slope and curve implementations.
source("38_gene_contacts/sites.R")
source("shared/precision.R")

# Join measured positions by the full coordinate and gene key. The P21
# score here is the log of a ratio, unlike subtraction of logs in 38g.
review_inputs <- function(folder = gene_table_dir) {
    pools <- fread(file.path(folder, "libraries.tsv"))[order(offset)]
    key <- c("chrom", "start", "gene")
    positions <- readRDS(file.path(folder, "scale_input.rds"))[, .(chrom, start, gene, ac20, bin_count, log_tss)]
    raw <- readRDS(file.path(folder, "secondary.rds"))
    grid <- readRDS(file.path(folder, "grid.rds"))
    for (x in list(positions, raw, grid)) stopifnot(!anyDuplicated(x, by = c("chrom", "start")), all(x$start %% 5000L == 0))
    i <- grid[positions, on = key, which = TRUE]
    j <- raw[positions, on = key, which = TRUE]
    stopifnot(!anyNA(i), !anyNA(j), all(positions[, .N, by = gene]$N >= 6L),
              all(positions$bin_count == tabulate(positions$gene + 1L)[positions$gene + 1L]))
    positions[, n := grid$n[i]]
    positions[, P21_IP_raw := raw$P21_IP[j]]
    positions[, P21_input_raw := raw$P21_input[j]]
    positions[, P21_IP := log2(P21_IP_raw + .01)]
    positions[, P21_input := log2(P21_input_raw + .01)]
    positions[, P21ratio := log2((P21_IP_raw + .01) / (P21_input_raw + .01))]
    positions[, index := .I]
    values <- list()
    for (k in c("H", "M", "T")) values[[k]] <- as.matrix(grid[i, paste0(k, pools$offset), with = FALSE])
    values$S <- values$M + values$H
    stopifnot(all(values$S > 0), max(values$S - values$T) < 1e-4)
    values$F <- (values$H / values$S) * 100
    stopifnot(identical(pools$offset, 0:15), !anyDuplicated(pools$sample_id))
    # Adult pairs match on sex and batch. At P12 use all opposite-genotype
    # pairs in each sex with no claim that two identically named mice match.
    pairs <- list()
    for (age in c("P12", "adult")) {
        names <- if (age == "P12") "sex" else c("sex", "batch")
        d <- pools[stage == age]
        pairs[[age]] <- d[, CJ(control = offset[condition == "control"] + 1L,
                              mutant = offset[condition == "mutant"] + 1L), by = names]
    }
    stopifnot(nrow(pairs$P12) == 8L, nrow(pairs$adult) == 4L)
    list(positions = positions, pools = pools, pairs = pairs, values = values)
}

# Direct Moore–Penrose pseudoinverse for the one- and two-column designs.
# Both designs have full column rank under the observed selections.
inverse_design <- function(x) {
    p <- svd(x)
    stopifnot(min(p$d) > max(p$d) * 1e-15)
    p$v %*% (t(p$u) / p$d)
}
# Sort observations separately in each direction. Count preceding bins
# per gene, preserving input order at a tie. The between slope uses one
# row per gene. The within slope uses weighted deviations of each bin.
review_selection <- function(x, score, shared = FALSE) {
    gene <- x[, .(average = mean(get(score)), size = .N), by = gene][order(gene)]
    n <- nrow(gene) %/% 5L
    high <- gene[order(-average)][1:n]
    low <- gene[order(average)][1:n]
    selected <- if (shared) rbind(high, low) else gene
    use <- x$gene %in% selected$gene
    sizes <- gene$size[match(x$gene, gene$gene)]
    tail <- sizes %/% 5L
    between <- within <- list()
    for (label in c("high", "low")) {
        sorted <- data.table(row = seq_len(nrow(x)), gene = x$gene, v = x[[score]])
        sorted <- if (label == "high") sorted[order(-v, row)] else sorted[order(v, row)]
        sorted[, rank := seq_len(.N), by = gene]
        position <- sorted$rank[order(sorted$row)]
        specific <- if (label == "high") high$gene else low$gene
        within[[label]] <- (position <= tail & use) / tail / nrow(selected)
        between[[label]] <- (x$gene %in% specific) / sizes / n
        stopifnot(abs(sum(within[[label]]) - 1) < 1e-10, abs(sum(between[[label]]) - 1) < 1e-10)
    }
    stopifnot(all(within$high * within$low == 0), all(between$high * between$low == 0))
    within$contrast <- within$high - within$low
    between$contrast <- between$high - between$low
    X <- cbind(1, selected$average)
    slope <- inverse_design(X)[2, ]
    between$slope <- slope[match(x$gene, selected$gene)] / sizes
    between$slope[!use] <- 0
    centered <- (x[[score]] - gene$average[match(x$gene, gene$gene)]) * use / sqrt(sizes)
    within$slope <- as.vector(inverse_design(matrix(centered, ncol = 1L))) / sqrt(sizes)
    difference <- list(contrast = within$contrast - between$contrast, slope = within$slope - between$slope)
    list(within = within, between = between, within_minus_between = difference)
}

# Integrate the signed gap between *quantile* functions of the two tails.
# This is independent of the survival-probability implementation in 38g.
transport_limits <- function(control, signed) {
    distribution <- function(w) {
        i <- which(w > 0)
        i <- i[order(control[i])]
        p <- cumsum(w[i])
        list(x = control[i], probability = p / tail(p, 1L))
    }
    high <- distribution(signed)
    low <- distribution(-signed)
    cuts <- sort(unique(c(0, high$probability, low$probability)))
    upper <- cuts[-1L]
    hi <- high$x[findInterval(upper, high$probability, left.open = TRUE) + 1L]
    lo <- low$x[findInterval(upper, low$probability, left.open = TRUE) + 1L]
    gap <- hi - lo
    value <- c(low = sum(diff(cuts) * pmin(0, gap)), high = sum(diff(cuts) * pmax(0, gap)))
    stopifnot(abs(sum(value) - weighted.mean(control, pmax(signed, 0)) +
                  weighted.mean(control, pmax(-signed, 0))) < 2e-9)
    value
}

# Change amount S first, then composition F. Also evaluate the reverse
# order and average the two allocations, before averaging across CpGs.
two_orders <- function(values, pairs) {
    terms <- list()
    for (age in names(pairs)) {
        a <- pairs[[age]]$control
        b <- pairs[[age]]$mutant
        first <- values$S[, b] * values$F[, a] / 100
        second <- values$S[, a] * values$F[, b] / 100
        before <- values$H[, a]
        after <- values$H[, b]
        amount <- rowMeans((first - before) + (after - second)) / 2
        composition <- rowMeans((second - before) + (after - first)) / 2
        terms[[age]] <- cbind(amount, composition)
    }
    terms$interaction <- terms$adult - terms$P12
    terms
}

# Orthogonal sex and genotype columns in the balanced P12 design give
# the coefficient directly. At both ages the uncertainties are conditional
# on the measured positions. No age pairing is implied.
review_uncertainty <- function(x, pools, pairs) {
    use <- pools$stage == "P12"
    y <- x[use]
    sex <- 2 * (pools$sex[use] == "male") - 1
    genotype <- 2 * (pools$condition[use] == "mutant") - 1
    young <- 2 * mean(y * genotype)
    residual <- y - mean(y) - sex * mean(sex * y) - genotype * young / 2
    v <- sum(residual^2) / 10
    diff <- x[pairs$adult$mutant] - x[pairs$adult$control]
    old <- mean(diff)
    w <- sum((diff - old)^2) / 12
    effect <- c(young, old, old - young)
    df <- c(5, 3, 1 / ((v / (v + w))^2 / 5 + (w / (v + w))^2 / 3))
    half <- qt(.975, df) * sqrt(c(v, w, v + w))
    data.table(stage = c("P12", "adult", "interaction"), estimate = effect,
               sample_lo = effect - half, sample_hi = effect + half, df = df)
}
