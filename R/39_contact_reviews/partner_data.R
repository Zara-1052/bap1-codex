# 39_contact_reviews/partner_data.R
# Independent reconstruction of adult changes and weighted ranks. This
# review also asks about S and an offset log ratio of H to M.
suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
setDTthreads(1L)
partner_inputs <- "38_gene_contacts/tables"
review_dir <- "39_contact_reviews/tables"
labels <- c("F", "T", "H", "M", "S", "logitF")
positions <- c("center", "same", "other")
autosomes <- paste0("chr", 1:19)

# Recover assignment from each library's sex, genotype and batch. Compute
# a sex-specific difference before averaging the sexes. The final index
# of the array is the batch at which the change was measured.
library_changes <- function(d, pools, prefix = "") {
    x <- list()
    for (mark in c("M", "H", "T")) {
        fields <- paste0(prefix, mark, pools$offset)
        x[[mark]] <- as.matrix(d[, ..fields])
    }
    x$S <- x$H + x$M
    x$F <- 100 * x$H / x$S
    x$F[x$S == 0] <- NA_real_
    x$logitF <- log((x$H + .25) / (x$M + .25))
    stopifnot(max(abs(x$S - x$T)) < 100)
    changes <- array(NA_real_, c(nrow(d), length(labels), 2L), list(NULL, labels, c("1", "2")))
    for (batch_id in 1:2) {
        difference <- list()
        for (sex_id in c("male", "female")) {
            use <- pools$sex == sex_id & pools$batch == batch_id
            ctrl <- which(use & pools$condition == "control")
            mut <- which(use & pools$condition == "mutant")
            stopifnot(length(ctrl) == 1L, length(mut) == 1L)
            difference[[sex_id]] <- vapply(labels, function(mark) x[[mark]][, mut] - x[[mark]][, ctrl], numeric(nrow(d)))
        }
        changes[, , batch_id] <- (difference$male + difference$female) / 2
    }
    list(change = changes, minimum = do.call(pmin, as.data.frame(x$S)))
}
partner_population <- function(name) {
    pools <- fread(file.path(partner_inputs, "libraries.tsv"))[stage == "adult"]
    if (name == "grid") {
        t <- readRDS(file.path(partner_inputs, "triples.rds"))
        grid <- readRDS(file.path(partner_inputs, "grid.rds"))
        depth <- fread(file.path(review_dir, "depth.tsv.gz"))
        stopifnot(identical(grid$chrom, depth$chrom), all(grid$start == depth$start), all(grid$n == depth$n))
        values <- library_changes(grid, pools)
        # Within a chromosome there are fewer than 100,000 bins. Use a
        # unique integer key so repeated appearances share one DNA record.
        key <- as.integer(sub("chr", "", grid$chrom)) * 100000 + grid$start %/% 5000L
        query <- as.integer(sub("chr", "", t$chrom)) * 100000 + as.matrix(t[, ..positions])
        i <- matrix(match(query, key), ncol = 3L)
        stopifnot(!anyDuplicated(key), !anyNA(i))
        t[, min_cg := pmin(grid$n[i[, 1]], grid$n[i[, 2]], grid$n[i[, 3]])]
        t[, max_cg := pmax(grid$n[i[, 1]], grid$n[i[, 2]], grid$n[i[, 3]])]
        t[, min_modified := pmin(values$minimum[i[, 1]], values$minimum[i[, 2]], values$minimum[i[, 3]])]
        t[, min_dep := pmin(depth$effective_minimum[i[, 1]], depth$effective_minimum[i[, 2]], depth$effective_minimum[i[, 3]])]
        t[, steps := abs(other - center)]
        y <- array(values$change[as.vector(i), , ], c(nrow(t), 3L, length(labels), 2L))
        stopifnot(all(is.finite(y)))
    } else {
        stopifnot(name == "peak")
        t <- readRDS(file.path(partner_inputs, "peak_contacts.rds"))
        y <- array(NA_real_, c(nrow(t), 3L, length(labels), 2L))
        for (i in 1:3) y[, i, , ] <- library_changes(t, pools, c("anchor_", "same_", "other_")[i])$change
        valid <- rowSums(!is.finite(y), dims = 1L) == 0L
        t <- t[valid]
        y <- y[valid, , , ]
    }
    dimnames(y) <- list(NULL, positions, labels, c("1", "2"))
    t[, chrom_id := as.integer(sub("chr", "", chrom))]
    list(rows = t, values = y)
}

# Average observed/expected contact separately by age over three libraries
# and by the partner's gene identity, in double precision.
partner_scores <- function(d, method = "ice_area", age = "P13") {
    v <- lapply(c("same", "other"), function(side) {
        ids <- paste0(age, "_ctrl_M", 1:3, "_", method, "_", side)
        Reduce("+", d[, ..ids]) / 3
    })
    setNames(v, c("same", "other"))
}
preference_screen <- function(x, y, ratio) {
    primary <- (x - y) / (x + y)
    primary[x + y == 0] <- 0
    pass <- primary > (ratio - 1) / (ratio + 1)
    difference <- pass != (x > ratio * y)
    if (any(difference)) {
        stopifnot(all(abs(x[difference] - ratio * y[difference]) <= 1e-14 * (1 + abs(ratio * y[difference]))))
    }
    pass
}
review_weight <- function(gene) 1 / tabulate(match(gene, unique(gene)))[match(gene, unique(gene))]

# Sort and accumulate tied groups in their first-appearance order. A row
# takes half the mass of its own tie. This definition is independent of
# the coordinate and gene ID and is valid for fractional weights.
review_rank <- function(values, weight) {
    i <- order(values, method = "radix")
    tied <- c(TRUE, diff(values[i]) != 0)
    group <- cumsum(tied)
    total <- as.vector(rowsum(weight[i], group, reorder = FALSE))
    midpoint <- (cumsum(total) - total / 2) / sum(total)
    answer <- numeric(length(values))
    answer[i] <- midpoint[group]
    answer
}
cross_triplet <- function(values, rows, batch, mark) {
    cbind(values[rows, 1, mark, batch], values[rows, 2, mark, 3L - batch], values[rows, 3, mark, 3L - batch])
}

# Center the raw observations and weighted ranks before taking products.
# This checks all terms of the sufficient-statistic formula in chapter 38.
partner_statistics <- function(x, w) {
    y <- cbind(apply(x, 2, review_rank, weight = w), x)
    means <- colSums(y * w) / sum(w)
    centered <- sweep(y, 2L, means, "-")
    covariance <- crossprod(centered * w, centered) / sum(w)
    sd <- sqrt(diag(covariance))
    corr <- covariance / outer(sd, sd)
    same <- abs(x[, 1] - x[, 2])
    other <- abs(x[, 1] - x[, 3])
    a <- weighted.mean(same, w)
    b <- weighted.mean(other, w)
    close <- weighted.mean((same < other) + .5 * (same == other), w)
    c(rho_same = corr[1, 2], rho_other = corr[1, 3], rho_gap = corr[1, 2] - corr[1, 3],
      closer = close, error_same = a, error_other = b, error_gap = b - a,
      scaled_cov = (covariance[4, 5] - covariance[4, 6]) / (sd[4] * sqrt(mean(sd[5:6]^2))),
      sd_same = sd[5], sd_other = sd[6], r_same = corr[4, 5], r_other = corr[4, 6],
      r_gap = corr[4, 5] - corr[4, 6])
}
partner_average <- function(y, select, w, mark) {
    a <- partner_statistics(cross_triplet(y, select, 1L, mark), w)
    b <- partner_statistics(cross_triplet(y, select, 2L, mark), w)
    (a + b) / 2
}
