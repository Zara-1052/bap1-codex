# 37_nuclear/partner_contrasts.R
# Translate directed chromosome-block counts to ratios within one library.
# Source and partner weights are the fractions of each bin covered by a panel.

# Keep the complete set and delete each chromosome in turn. Both orientations
# must disappear. There are no self-chromosome contacts in this array.
omit_chromosomes <- function(values) {
    stopifnot(all(diag(values) == 0))
    total <- sum(values)
    c(total, total - colSums(values) - rowSums(values))
}

pair_estimates <- function(blocks, scale, source, target) {
    x <- blocks[[scale]]
    a <- match(source, blocks$names)
    b <- match(target, blocks$names)
    all <- match("all", blocks$names)
    size <- blocks$size
    n <- size[, all]
    total <- x[, , all, all]
    stopifnot(all(n > 0), all(total[row(total) != col(total)] > 0),
              all(x[, , a, b] == t(x[, , b, a])))
    # Uniform expectation distributes a chromosome-pair total over all
    # possible valid pairs. Conditional expectation preserves both marginals.
    possible <- outer(size[, a], size[, b])
    diag(possible) <- 0
    average <- total / outer(n, n)
    uniform <- possible * average
    denominator <- total
    diag(denominator) <- 1
    conditional <- x[, , a, all] * x[, , all, b] / denominator
    mean_pair <- average
    diag(mean_pair) <- 1
    observed <- x[, , a, b]
    values <- data.table(omit = c("none", blocks$chrom), source, target,
                         obs = omit_chromosomes(observed), unif_exp = omit_chromosomes(uniform),
                         cond_exp = omit_chromosomes(conditional), possible = omit_chromosomes(possible),
                         normalized = omit_chromosomes(observed / mean_pair))
    stopifnot(all(as.matrix(values[, 4:8]) > 0))
    values[, block_mean := normalized / possible]
    values[, normalized := NULL]
    values[, uniform := obs / unif_exp]
    values[, preference := obs / cond_exp]
    values[, supply := cond_exp / unif_exp]
    stopifnot(max(abs(values$uniform - values$preference * values$supply)) < 1e-10)
    values
}

# All 13 panels can be compared with either enhancer windows or gene
# windows. For the remaining 11 add within-panel self-preference as well.
contact_pairs <- function(panels) {
    others <- setdiff(panels, c("enh", "gene"))
    rbind(data.table(source = panels, target = "enh"), data.table(source = panels, target = "gene"),
          data.table(source = others, target = others))
}
direct_contrasts <- function(pairs) {
    alternatives <- data.table(
        first = c("enh", "enh", "enh", "strong", "weak", "strong", "etv_loss", "etv1_tx_loss", "etv1_tx_loss"),
        second = c("gene", "lab", "hgd", "NC", "NC", "weak", "etv_gain", "etv1_tx_gain", "brd4_tx_loss"))
    ids <- paste(pairs$source, "to", pairs$target, sep = "_")
    identity <- diag(nrow(pairs))
    dimnames(identity) <- list(ids, ids)
    extra <- lapply(seq_len(nrow(alternatives)), function(k) {
        i <- alternatives$first[k]
        j <- alternatives$second[k]
        # Differences of log2 preferences are log2 preference ratios.
        enh <- identity[paste0(i, "_to_enh"), ] - identity[paste0(j, "_to_enh"), ]
        gene <- identity[paste0(i, "_to_gene"), ] - identity[paste0(j, "_to_gene"), ]
        self <- identity[paste(i, "to", i, sep = "_"), ] - identity[paste(j, "to", j, sep = "_"), ]
        m <- rbind(to_enh = enh, to_gene = gene, to_enh_over_gene = enh - gene, self = self)
        rownames(m) <- paste(i, "vs", j, rownames(m), sep = "_")
        m
    })
    mixing <- identity["enh_to_enh", ] + identity["gene_to_gene", ] - 2 * identity["enh_to_gene", ]
    rbind(identity, do.call(rbind, extra), enh_gene_mixing = mixing)
}
# Apply the same explicit contrast definitions across independent measures.
contrast_scores <- function(d, contrasts) {
    metrics <- c("uniform", "supply", "preference", "block_mean")
    d[, {
        keys <- paste(source, "to", target, sep = "_")
        index <- match(colnames(contrasts), keys)
        stopifnot(!anyDuplicated(keys), !anyNA(index), length(index) == .N)
        signals <- log2(as.matrix(.SD[, metrics, with = FALSE])[index, , drop = FALSE])
        estimates <- contrasts %*% signals
        list(metric = rep(colnames(estimates), each = nrow(estimates)),
             contrast = rep(rownames(estimates), ncol(estimates)), log2 = as.vector(estimates))
    }, by = .(scale, sample, omit), .SDcols = c(metrics, "source", "target")][]
}
