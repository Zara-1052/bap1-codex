# 38_gene_contacts/scale_data.R
# Shared measured positions and rankings for sections 38g–i. Return bins
# in the original mm10 input order, with a row index into each DNA matrix.
source("38_gene_contacts/sites.R")
source("38_gene_contacts/outcomes.R")
source("shared/precision.R")

ranking_scores <- c("ac20", "ac14", "ac10", "P21ratio", "P21_IP", "P21_input",
                    "P7ratio", "P7_input", "c_adult_ac")
two_scores <- c("ac20", "P21ratio")
scale_keys <- c("chrom", "start", "gene")

scale_materials <- function(folder = gene_table_dir) {
    pools <- fread(file.path(folder, "libraries.tsv"))
    stopifnot(identical(pools$offset, 0:15), all(pools$batch == c(rep(3, 8), rep(1:2, 4))),
              identical(pools$condition, rep(rep(c("control", "mutant"), each = 4), 2)),
              identical(pools$stage, rep(c("P12", "adult"), each = 8)),
              identical(pools$sex, rep(c("female", "female", "male", "male"), 4)))
    bins <- readRDS(file.path(folder, "scale_input.rds"))
    laas <- readRDS(file.path(folder, "secondary.rds"))
    grid <- readRDS(file.path(folder, "grid.rds"))
    stopifnot(!anyDuplicated(bins, by = scale_keys), !anyDuplicated(grid, by = scale_keys),
              identical(bins[, ..scale_keys], laas[, ..scale_keys]))
    i <- grid[bins, on = scale_keys, which = TRUE]
    stopifnot(!anyNA(i), !anyDuplicated(i))
    bins[, n := grid$n[i]]
    bins[, index := .I]

    # P7 and P21 refer to a different study. Subtracting the two logs gives
    # log2 of the IP/input ratio with the same offset on each raw mean.
    for (age in c("P7", "P21")) {
        ip <- paste0(age, "_IP")
        input <- paste0(age, "_input")
        set(bins, j = ip, value = log2(.01 + laas[[ip]]))
        set(bins, j = input, value = log2(.01 + laas[[input]]))
        set(bins, j = paste0(age, "ratio"), value = bins[[ip]] - bins[[input]])
    }
    stopifnot(all(is.finite(as.matrix(bins[, ..ranking_scores]))))
    dna <- bin_chemistry(grid[i], 0:15)
    dna$S <- dna$M + dna$H
    dna <- dna[c("M", "H", "T", "S", "F")]
    stopifnot(all(dna$S > 0), all(dna$S <= dna$T + .0001), min(bins$n) >= 10L)
    for (mark in c("M", "H", "T", "F")) {
        check <- adult_batches(dna[[mark]][, 9:16])
        previous <- as.matrix(bins[, paste0(mark, 1:2), with = FALSE])
        stopifnot(max(abs(previous - check)) < 1e-10)
    }
    list(bins = bins, dna = dna, pools = pools)
}

# Scope is defined before ranking. A restriction on bin quality or location
# can push a formerly eligible gene below the six-position minimum.
scale_population <- function(bins, scope, omit = 0L) {
    x <- bins[cc != omit]
    if (scope == "long") x <- x[bin_count >= 20L]
    if (scope == "many_CGs") x <- x[n >= 25L]
    if (scope == "interior") x <- x[log_tss >= log(20000)]
    sizes <- x[, .N, by = gene]
    x[gene %in% sizes[N >= 6L, gene]]
}

# Return sums in ascending gene order. Each chromosome subset carries the
# selected original bin indexes so these sums never mix assays across rows.
by_gene_sum <- function(values, group) {
    rowsum(values, group, reorder = TRUE)
}

# Define both tails in one pass. Gene means use all bins. For ties at a cut,
# rank by order of entry into the position table (within a chromosome).
rank_positions <- function(bins, score) {
    ids <- sort(unique(bins$gene))
    index <- match(bins$gene, ids)
    n <- tabulate(index, nbins = length(ids))
    stopifnot(min(n) >= 6L, length(ids) > 9L)
    x <- bins[[score]]
    gene_score <- as.vector(by_gene_sum(x, index)) / n
    gene_order <- order(gene_score, seq_along(ids))
    gene_rank <- match(seq_along(ids), gene_order)
    size <- length(ids) %/% 5L
    gene_low <- gene_rank <= size
    gene_high <- gene_rank > length(ids) - size
    stopifnot(min(gene_score[gene_high]) > max(gene_score[gene_low]))
    positions <- data.table(gene = bins$gene, score = x, gene_index = index, n = n[index],
        gene_score = gene_score[index], gene_rank = gene_rank[index],
        gene_high = gene_high[index], gene_low = gene_low[index])
    # Sorting first by gene, then the score and original position reproduces
    # the two distinct 'first' tie orders, including exact zeros in a track.
    start_rank <- cumsum(n) - n
    positions[, from_top := order(order(gene, -score, seq_along(score))) - start_rank[gene_index]]
    positions[, from_bottom := order(order(gene, score, seq_along(score))) - start_rank[gene_index]]
    positions[, high := from_top <= n %/% 5L]
    positions[, low := from_bottom <= n %/% 5L]
    invalid <- positions[high & low]
    if (nrow(invalid)) { print(invalid[1]); stop("Overlapping local tails for ", score) }
    positions
}

# For a shared set, even the within-gene comparison is limited to genes
# in either extreme fifth. The between-gene tails themselves do not change.
# Slope weights use all selected bins. Each gene contributes unit total mass.
scale_weights <- function(ranked, shared = FALSE) {
    r <- ranked
    base <- !shared | r$gene_high | r$gene_low
    w <- 1 / r$n
    included_genes <- sum(base * w)
    tail_size <- uniqueN(r$gene[r$gene_high])
    high <- (r$high & base) / (r$n %/% 5L) / included_genes
    low <- (r$low & base) / (r$n %/% 5L) / included_genes
    gene_high <- w * r$gene_high / tail_size
    gene_low <- w * r$gene_low / tail_size
    stopifnot(max(abs(colSums(cbind(high, low, gene_high, gene_low)) - 1)) < 1e-10)
    # Once the predictor is centered, the least-squares slope is a weighted
    # sum of responses. Within a gene center on that gene's own mean.
    mean_score <- mean(r$gene_score[base & !duplicated(r$gene)])
    predictor <- cbind(within = r$score - r$gene_score, between = r$gene_score - mean_score)
    slope <- vapply(seq_len(ncol(predictor)), function(j) {
        x <- predictor[, j]
        m <- w * base * x
        stopifnot(abs(sum(m)) < 1e-7, sum(m * x) > 0)
        m / sum(m * x)
    }, numeric(nrow(r)))
    stopifnot(max(abs(crossprod(r$score, slope) - 1)) < 1e-8)
    within <- cbind(high, low, contrast = high - low, slope = slope[, 1])
    between <- cbind(high = gene_high, low = gene_low, contrast = gene_high - gene_low, slope = slope[, 2])
    difference <- (within - between)[, c("contrast", "slope")]
    list(within = within, between = between, within_minus_between = difference)
}
