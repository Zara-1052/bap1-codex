# 38_gene_contacts/peak_arms.R
# Compare CpGs in a full H2AK119ub gain interval with different CpGs
# elsewhere in the same gene. Sites are ordered by genomic position.
source("38_gene_contacts/sites.R")
source("38_gene_contacts/site_means.R")

# The female and male controls in one adult batch supply the matching bins.
# At P12 the female and male controls share a suffix, 1 or 2.
# Preserve float32 means when assigning equality at a 5- or 10-point cut.
control_bins <- function(sites, batch) {
    a <- 7L + batch
    mean_of_two <- function(mark, first) {
        x <- sites[[paste0(mark, first)]]
        y <- sites[[paste0(mark, first + 2L)]]
        float32((x + y) / 2)
    }
    total <- pmin(19L, floor(mean_of_two("T", a) / 5))
    hydroxy <- pmin(19L, floor(mean_of_two("H", a) / 5))
    early_total <- pmin(9L, floor(mean_of_two("T", a - 8L) / 10))
    list(T = total, TH = 20L * total + hydroxy, THearly = 200L * total + 10L * hydroxy + early_total)
}

# Compensated double-precision sum of the stratum means in each gene.
# Return rows in increasing gene order. The one-stratum case is unchanged.
combine_strata <- function(values, gene) {
    n <- tabulate(match(gene, unique(gene)))
    if (max(n) == 1L) return(values)
    first <- cumsum(n) - n + 1L
    total <- lost <- matrix(0, length(n), ncol(values), dimnames = list(NULL, colnames(values)))
    for (k in seq_len(max(n))) {
        i <- which(n >= k)
        j <- first[i] + k - 1L
        x <- values[j, , drop = FALSE] - lost[i, , drop = FALSE]
        prior <- total[i, , drop = FALSE]
        updated <- prior + x
        lost[i, ] <- (updated - prior) - x
        total[i, ] <- updated
    }
    total
}

# A single gene by gain by control bin is the initial unit. Require both
# arms in a stratum before combining stratum means. Report actual counts
# without matching or the sum of smaller counts across matching strata.
arm_means <- function(sites, include, evaluate, match_code = NULL, minimum = 10L) {
    matched <- !is.null(match_code)
    if (!matched) match_code <- rep(0L, nrow(sites))
    available <- data.table(row = which(include), gene = sites$gene[include],
                            gain = sites$Up[include], code = match_code[include])
    strata <- available[, .(inside = sum(gain), rest = sum(!gain)), by = .(gene, code)]
    strata[, mass := pmin(inside, rest)]
    strata[, total := sum(mass), by = gene]
    keep <- strata[mass > 0L & total >= minimum][order(gene, code)]
    keep[, group_id := .I]
    selected <- available[keep, on = .(gene, code), nomatch = NULL][order(row)]
    stopifnot(nrow(selected) == sum(keep$inside + keep$rest), !anyDuplicated(selected$row))
    # Group 1/2 denotes inside/rest in the first stratum, 3/4 the second.
    group <- 2L * selected$group_id - as.integer(selected$gain)
    columns <- unlist(lapply(c("M", "H", "T"), paste0, c(evaluate, evaluate + 4L)))
    y <- site_means(as.matrix(sites[selected$row, ..columns]), group)
    inside <- seq.int(1L, nrow(y$means), by = 2L)
    stopifnot(all(y$n[inside] == keep$inside), all(y$n[inside + 1L] == keep$rest))
    combine <- function(rows, arm) {
        if (matched) {
            weight <- keep$mass / keep$total
            values <- combine_strata(y$means[rows, , drop = FALSE] * weight, keep$gene)
            counts <- keep$total[!duplicated(keep$gene)]
        } else {
            values <- y$means[rows, , drop = FALSE]
            counts <- keep[[arm]]
        }
        list(gene = unique(keep$gene), values = values, n = counts)
    }
    list(inside = combine(inside, "inside"), rest = combine(inside + 1L, "rest"), strata = strata)
}

# Separate the 5mCG change into an amount term and a composition term
# within each matched adult pair. A zero typed sum makes the share missing,
# while the original 5mCG, 5hmCG and total quantities remain defined.
arm_change <- function(measured, evaluate) {
    ids <- c(evaluate, evaluate + 4L)
    values <- lapply(c("M", "H", "T"), function(mark) measured$values[, paste0(mark, ids), drop = FALSE])
    names(values) <- c("M", "H", "T")
    values$S <- values$M + values$H
    share <- values$H / values$S
    share[values$S <= 0] <- NA_real_
    values$F <- 100 * share
    a <- seq_along(evaluate)
    b <- a + length(a)
    response <- data.table(gene = measured$gene)
    for (key in names(values)) {
        x <- values[[key]]
        set(response, j = paste0("control_", key), value = rowMeans(x[, a, drop = FALSE]))
        set(response, j = key, value = rowMeans(x[, b, drop = FALSE] - x[, a, drop = FALSE]))
    }
    average_share <- (share[, a, drop = FALSE] + share[, b, drop = FALSE]) / 2
    response[, amount := rowMeans((1 - average_share) *
        (values$S[, b, drop = FALSE] - values$S[, a, drop = FALSE]))]
    response[, composition := M - amount]
    response[, den := measured$n]
    response
}
