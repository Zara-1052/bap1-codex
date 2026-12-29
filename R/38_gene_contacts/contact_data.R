# 38_gene_contacts/contact_data.R
# Keep the focal, same-gene and other-gene assignment in every comparison.
source("38_gene_contacts/scale_data.R")
source("38_gene_contacts/scale_models.R")
contact_ages <- c("P13", "adult")
contact_arms <- c("center", "same", "other")
contact_libraries <- paste0(rep(contact_ages, each = 3), "_ctrl_M", rep(1:3, 2))

# Map repeated appearances of the same DNA bin to a single grid record.
grid_index <- function(triplets, grid) {
    key <- grid[, .(chrom, bin = start %/% 5000L)]
    stopifnot(!anyDuplicated(key, by = c("chrom", "bin")))
    i <- vapply(contact_arms, function(side) {
        requested <- data.table(chrom = triplets$chrom, bin = triplets[[side]])
        key[requested, on = .(chrom, bin), which = TRUE]
    }, integer(nrow(triplets)))
    stopifnot(!anyNA(i), all(grid$gene[i[, 1]] == triplets$focal), all(grid$gene[i[, 2]] == triplets$focal),
              all(grid$gene[i[, 3]] == triplets$partner))
    i
}

# Return one array per endpoint [triplet, position, adult batch]. The
# change in each batch averages the matched female and male differences.
# Allow a peak only if every adult share is measured in every arm.
contact_population <- function(tag, folder = gene_table_dir) {
    if (tag == "grid") {
        t <- readRDS(file.path(folder, "triples.rds"))
        grid <- readRDS(file.path(folder, "grid.rds"))
        ix <- grid_index(t, grid)
        y <- bin_chemistry(grid)
        stopifnot(all(is.finite(y$F)))
        t[, distance := 5 * abs(center - same)]
        valid <- rep(TRUE, nrow(t))
        values <- lapply(y, function(mark) {
            changes <- adult_batches(mark)
            array(changes[as.vector(ix), ], c(nrow(t), 3L, 2L))
        })
    } else {
        stopifnot(tag == "peak")
        t <- readRDS(file.path(folder, "peak_contacts.rds"))
        stopifnot(!anyDuplicated(t$focal), !anyDuplicated(t$partner))
        t[, distance := kb]
        arms <- lapply(c("anchor_", "same_", "other_"), function(k) bin_chemistry(t, prefix = k))
        valid <- Reduce("&", lapply(arms, function(x) rowSums(is.finite(x$F)) == 8L))
        values <- list()
        for (mark in names(arms[[1]])) {
            z <- array(NA_real_, c(sum(valid), 3L, 2L))
            for (j in 1:3) z[, j, ] <- adult_batches(arms[[j]][[mark]][valid, ])
            values[[mark]] <- z
        }
    }
    t[, original_row := .I]
    excluded <- t[!valid, .(original_row, chrom, focal, partner)]
    t <- t[valid]
    t[, cc := as.integer(sub("chr", "", chrom))]
    stopifnot(setequal(t$cc, 1:19), all(t[, uniqueN(cc), by = focal]$V1 == 1L))
    list(triplets = t, values = values, excluded = excluded)
}

# Compare observed/expected contacts without a pseudocount. A pair with
# zero total returns zero. It is in neither positive nor negative subset.
contact_vote <- function(same, other) {
    denominator <- same + other
    v <- (same - other) / denominator
    v[denominator == 0] <- 0
    v
}
# Return a matrix per age per arm. Within a matrix columns are the three
# individual libraries. Compute differences *after* taking library means.
contact_preference <- function(triplets, assay = "ice_area", genotype = "ctrl") {
    scores <- list()
    for (age in contact_ages) {
        ids <- paste0(age, "_", genotype, "_M", 1:3)
        get_arm <- function(arm) as.matrix(triplets[, paste(ids, assay, arm, sep = "_"), with = FALSE])
        a <- get_arm("same")
        b <- get_arm("other")
        stopifnot(all(is.finite(a)), all(is.finite(b)), min(a) >= 0, min(b) >= 0)
        same <- (a[, 1] + a[, 2] + a[, 3]) / 3
        other <- (b[, 1] + b[, 2] + b[, 3]) / 3
        scores[[age]] <- list(same = same, other = other, vote = contact_vote(same, other),
            libraries = contact_vote(a, b))
    }
    scores
}
# A 1.5-fold ratio is a vote > .2. Use strict inequalities as recorded.
# The range sensitivity uses left-open, right-closed intervals.
contact_masks <- function(preference, full = TRUE) {
    early <- preference$P13$vote
    adult <- preference$adult$vote
    masks <- list(all = rep(TRUE, length(early)), same = early > 0, other = early < 0,
        both_same = early > 0 & adult > 0, both_other = early < 0 & adult < 0,
        P13_same15 = early > .2, P13_other15 = early < -.2,
        both_same15 = early > .2 & adult > .2, both_other15 = early < -.2 & adult < -.2)
    if (full) {
        edges <- c(-1.1, -1/3, -.2, 0, .2, 1/3, 1.1)
        for (j in 1:6) masks[[paste0("range", j - 1L)]] <- early > edges[j] & early <= edges[j + 1L]
        masks$adult_same <- adult > 0
        masks$adult_other <- adult < 0
        masks$adult_same15 <- adult > .2
        masks$adult_other15 <- adult < -.2
    }
    masks
}
