# 34_regional/block_means.R
# The same ordered mean is used for genome blocks and age-matched strata.
source("32_promoters/region_marks.R")
# 'groups' gives the label of every row of x. Return the parent of each
# input row, all counts and one mean per group in lexical coordinate order.
# Preserve order within each group to reproduce near ties exactly.
regional_groups <- function(x, groups) {
    groups <- as.data.table(groups)
    x <- as.matrix(x)
    fields <- names(groups)
    stopifnot(nrow(groups) == nrow(x), !anyNA(groups), all(is.finite(x)))
    ids <- unique(groups)
    setorderv(ids, fields)
    index <- ids[groups, on = fields, which = TRUE]
    stopifnot(!anyNA(index), length(index) == nrow(x))
    rows <- order(index, method = "radix")
    n <- tabulate(index, nrow(ids))
    sums <- group_totals(index[rows], x[rows, , drop = FALSE], nrow(ids))
    list(key = ids, index = index, n = n, mean = sums / n)
}
# Use fixed, non-overlapping intervals on each chromosome. A block of k
# potential 25 kb children needs at least three quarters of those children.
regional_blocks <- function(d, fields, k) {
    block <- regional_groups(d[, ..fields], d[, .(chrom, block = start %/% (25000L * k))])
    block$eligible <- block$n >= .75 * k
    block
}
