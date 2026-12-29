# 38_gene_contacts/section_38p1_variance.R
# Where is the reproducible DNA response, between genes or within them?
# Unit  one bin's adult mutant-minus-control change in each DNA batch
# Inputs  38c grid and 38d1–2 RNA and chromatin identities
# Outputs  tables/anatomy.tsv and anatomy_bins.rds
# Working directory  research/R. Rscript 38_gene_contacts/section_38p1_variance.R

source("38_gene_contacts/contact_data.R")
source("38_gene_contacts/contact_statistics.R")
out <- gene_table_dir
grid <- readRDS(file.path(out, "grid.rds"))
state <- readRDS(file.path(out, "states.rds"))
external <- readRDS(file.path(out, "external.rds"))
changes <- lapply(bin_chemistry(grid), adult_batches)
stopifnot(identical(grid[, ..scale_keys], state[, ..scale_keys]),
          identical(grid[, ..scale_keys], external[, ..scale_keys]))

# 38p.1  Start with genes represented by at least six bins -----------------
# Batches use disjoint pools. Their covariance measures consistency of
# the observed response under the assumption of independent batch noise.
# A decomposition of one batch's variance would include unrepeated noise.
grid[, positions := .N, by = gene]
use <- grid$positions >= 6
example <- grid[use, .(chrom, start, gene)]
example <- cbind(example, as.data.table(changes$F[use, ]))
example[, mean1 := mean(batch1), by = gene]
example[, mean2 := mean(batch2), by = gene]
example[, within1 := batch1 - mean1]
example[, within2 := batch2 - mean2]
print(head(example))
print(example[, .(n = .N, mean_cross_product = mean(within1 * within2))])

# 38p.2  Use the same weights on the full, between and within terms ---------
# Equal gene mass gives weight 1/n per bin. Equal bin mass gives weight
# one and allows long genes to dominate. Chromosome omissions renormalize
# after deleting all bins and genes in that chromosome.
covariance_parts <- function(table, values, method) {
    g <- match(table$gene, sort(unique(table$gene)))
    n <- tabulate(g)
    stopifnot(min(n) > 1L)
    chromosome <- as.integer(sub("chr", "", table$chrom))
    stopifnot(all(chromosome == chromosome[match(g, g)]), setequal(chromosome, 1:19))
    means <- rowsum(values, g) / n
    fitted <- means[g, ]
    residual <- values - fitted
    w <- if (method == "gene") 1 / n[g] else rep(1, nrow(table))
    moments <- cbind(1, values, values[, 1] * values[, 2], fitted[, 1] * fitted[, 2],
                     residual[, 1] * residual[, 2], values^2, fitted^2) * w
    total <- chromosome_sums(moments, chromosome)
    average <- total / total[, 1]
    baseline <- average[, 2] * average[, 3]
    all <- average[, 4] - baseline
    between <- average[, 5] - baseline
    within <- average[, 6]
    stopifnot(all(all > 0), max(abs(all - between - within)) < 1e-10)
    raw_var <- average[, 7:8] - average[, 2:3]^2
    mean_var <- average[, 9:10] - average[, 2:3]^2
    cbind(cross = all, between = between, within = within,
          share_between = between / all, within_share = within / all,
          single_between = rowMeans(mean_var) / rowMeans(raw_var),
          batch_r = all / sqrt(raw_var[, 1] * raw_var[, 2]))
}

# 38p.3  Is the conclusion stable when the sampling rule changes? -----------
# The body and depth filters may leave just one interval. Recheck the
# two-bin requirement after applying them to preserve within-gene variation.
n <- grid$positions
present <- is.finite(state$ar_tpm) & is.finite(external$adult_gc)
populations <- list(six = n >= 6L, three = n >= 3L, two = n >= 2L, twelve = n >= 12L,
    twenty = n >= 20L, short = n >= 2L & n <= 5L, body = n >= 6L & grid$whole,
    deep = n >= 6L & grid$n >= 25L, expression = n >= 6L & present,
    exact = n >= 6L & present & state$rna_exact & external$symbol_match)
members <- results <- list()
for (sample in names(populations)) {
    i <- which(populations[[sample]])
    counts <- tabulate(grid$gene[i] + 1L)
    i <- i[counts[grid$gene[i] + 1L] > 1L]
    members[[sample]] <- i
    for (method in c("gene", "bin")) {
        metrics <- lapply(changes, function(x) covariance_parts(grid[i], x[i, ], method))
        for (pair in list(c("F", "T"), c("H", "M"), c("H", "T"))) {
            a <- metrics[[pair[1]]][, "share_between"]
            b <- metrics[[pair[2]]][, "share_between"]
            metrics[[paste(pair, collapse = "-")]] <- cbind(share_between = a - b)
        }
        for (mark in names(metrics)) {
            interval <- apply(metrics[[mark]], 2, genomic_interval)
            results[[paste(sample, method, mark)]] <- data.table(sample, weight = method, bins = length(i),
                genes = uniqueN(grid$gene[i]), mark, stat = colnames(interval),
                mean = interval[1, ], lo = interval[2, ], hi = interval[3, ])
        }
    }
}
table <- rbindlist(results)
print(table[sample == "six" & stat == "share_between"])
saveRDS(members, file.path(out, "anatomy_bins.rds"))
write_precise(table, file.path(out, "anatomy.tsv"))
cat("Saved covariance components under", length(populations), "sampling choices in", out, "\n")
