# 38_gene_contacts/site_means.R
# The earlier CpG tables store single-precision percentages. The group means
# were also accumulated at that precision, with compensation for rounding.
# Process the first site of every bin, then every second site and so on.
# This preserves input order within each bin and exposes the rounding step.
# Return one row per integer group ID in increasing order.
site_means <- function(values, group) {
    stopifnot(nrow(values) == length(group), !anyNA(group), !anyNA(values))
    ids <- sort(unique(group))
    index <- match(group, ids)
    n <- tabulate(index, nbins = length(ids))
    by_order <- order(index, seq_along(index))
    first <- cumsum(n) - n + 1L
    total <- lost <- matrix(0, length(ids), ncol(values), dimnames = list(NULL, colnames(values)))
    for (k in seq_len(max(n))) {
        i <- which(n >= k)
        j <- by_order[first[i] + k - 1L]
        x <- float32(values[j, , drop = FALSE] - lost[i, , drop = FALSE])
        prior <- total[i, , drop = FALSE]
        updated <- float32(prior + x)
        lost[i, ] <- float32(float32(updated - prior) - x)
        total[i, ] <- updated
    }
    list(ids = ids, n = n, means = float32(total / n))
}
