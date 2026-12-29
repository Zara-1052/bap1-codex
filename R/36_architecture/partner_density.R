# 36_architecture/partner_density.R
# Columns of a contact matrix are possible partners. Exclude self-pairs
# before deciding whether to restrict partners to the common assay mask.
partner_mean <- function(counts, composition) {
    depth <- rowSums(counts)
    numerator <- as.vector(counts %*% composition)
    ifelse(depth > 0, numerator / depth, NA_real_)
}

# Masks use distance in integer-centered bins and a separate chromosome
# comparison. The "far" category includes trans contacts. "ultra" is cis.
megabase_distances <- function(rows) {
    trans <- outer(rows$chrom, rows$chrom, "!=")
    distance <- abs(outer(rows$center, rows$center, "-")) / 1e6
    distance[trans] <- 255L
    list(all = distance > 0, near = distance > 0 & distance < 10,
         ultra = distance >= 10 & !trans, trans = trans,
         far = distance >= 10, cis = !trans & distance > 0)
}

density_scores <- function(map, grid, use, masks) {
    diag(map) <- 0
    counts <- map[use, , drop = FALSE]
    known <- is.finite(grid$cpg)
    auto <- known & grid$aut
    per_million <- grid$cpg * 1e6
    scores <- list(color = partner_mean(counts[, known], per_million[known]),
                   auto = partner_mean(counts[, auto], per_million[auto]))
    common <- counts[, use]
    amounts <- list()
    for (label in names(masks)) {
        selected <- common * masks[[label]]
        scores[[label]] <- partner_mean(selected, per_million[use])
        amounts[[label]] <- rowSums(selected)
    }
    for (channel in c("near","ultra","trans")) {
        scores[[paste0("w_", channel)]] <- amounts[[channel]] / amounts$all
    }
    stopifnot(all(abs(scores$w_near + scores$w_ultra + scores$w_trans - 1) < 1e-12))
    scores
}
