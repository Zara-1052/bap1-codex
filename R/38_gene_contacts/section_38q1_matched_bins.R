# 38_gene_contacts/section_38q1_matched_bins.R
# At similar starting chemistry, do active positions gain more total CG?
# Unit  one high and one low position within a gene under a fixed selection
# Inputs  38c common DNA, 38f measured genes and normal reference levels
# Outputs  tables/selection_pairs.rds, local_effects.tsv, local_matching.rds
# Working directory  research/R. Rscript 38_gene_contacts/section_38q1_matched_bins.R
#
# This was an earlier within-gene analysis. These observations motivated
# the later comparison of within-gene and between-gene changes in 38g.

source("38_gene_contacts/scale_fifths.R")
source("38_gene_contacts/review_changes.R")
out <- gene_table_dir
material <- scale_materials()
bins <- material$bins
dna <- material$dna
references <- c("ac10", "ac14", "ac20", "RNA", "c_adult_ac")
lab <- c("d_adult_ub", "d_adult_ac", "d_adult_atac", "RNA_diff", "ac20", "ac10", "ac14", "log_tss", "log_n")
chemistry <- c("T", "H", "F", "M")
close <- c(T = 5, H = 3, young_T = 5, young_H = 3)
pool_labels <- c("F1", "F2", "M1", "M2")
populations <- list(all = bins, interior = bins[log_tss >= log(20000)],
                    coverage = bins[RNA_c >= 50 & log_n >= log(25)])

# 38q.1  Form every high-low pair within each gene ---------------------------
# A fully tied gene cannot supply an orientation. If the candidate tails
# overlap, remove the shared bins and check for strict score separation
# before enumerating all combinations. Keep zero-based source indexes.
tail_pairs <- function(x, reference) {
    rank <- data.table(gene = x$gene, row = x$index - 1L, value = x[[reference]])
    rank[, n := .N, by = gene]
    rank[, high := frank(-value, ties.method = "first") <= n %/% 5L, by = gene]
    rank[, low := frank(value, ties.method = "first") <= n %/% 5L, by = gene]
    eligible <- rank[n >= 6L & xor(high, low)]
    a <- eligible[high == TRUE, .(minimum = min(value)), by = gene]
    b <- eligible[low == TRUE, .(maximum = max(value)), by = gene]
    both <- a[b, on = "gene", nomatch = NULL][minimum > maximum, gene]
    high <- eligible[high == TRUE & gene %in% both, .(gene, i = row)]
    low <- eligible[low == TRUE & gene %in% both, .(gene, j = row)]
    pairs <- low[high, on = "gene", allow.cartesian = TRUE][, .(gene, i, j)]
    stopifnot(all(bins[[reference]][pairs$i + 1L] > bins[[reference]][pairs$j + 1L]))
    list(pairs = pairs, choices = rank)
}

# 38q.2  Freeze a baseline from the unused batch ----------------------------
# Distances use both P12 and adult T and H. At P12 these suffixes identify
# a control pair, not a shared processing batch with the adult samples.
control_values <- function(batch) {
    j <- c(batch, batch + 2L)
    cbind(T = pool_mean(dna$T[, j + 8L]), H = pool_mean(dna$H[, j + 8L]),
          young_T = pool_mean(dna$T[, j]), young_H = pool_mean(dna$H[, j]))
}
closest_pair <- function(pairs, baseline, limits) {
    gap <- abs(baseline[pairs$i + 1L, ] - baseline[pairs$j + 1L, ])
    pass <- rowSums(sweep(gap, 2, limits, ">")) == 0L
    score <- sweep(gap, 2, limits, "/")^2
    distance <- Reduce("+", as.data.frame(score))
    selected <- copy(pairs[pass])
    selected[, score := distance[pass]]
    setorder(selected, score, i, j)
    chosen <- selected[!duplicated(gene)]
    list(chosen = chosen, n_eligible = nrow(selected), score = distance, eligible = pass)
}
example <- tail_pairs(bins, "ac20")
pair <- closest_pair(example$pairs, control_values(1L), close)
print(head(pair$chosen))
cat(nrow(example$pairs), "P20 candidate pairs,", pair$n_eligible, "pass and",
    nrow(pair$chosen), "genes contribute one pair\n")

# 38q.3  Distinguish responses, control values and signed age differences ---
# A held-out adult change uses neither adult control in the matching step.
# Chromatin shifts are percentile points. RNA_diff is on the log2 scale.
readouts <- function(test) {
    response <- list()
    for (mark in chemistry) {
        x <- dna[[mark]]
        response[[mark]] <- x[, 12L + test, drop = FALSE] - x[, 8L + test, drop = FALSE]
        response[[paste0("ctrl_", mark)]] <- x[, 8L + test, drop = FALSE]
    }
    for (mark in c("T", "H")) {
        y <- dna[[mark]]
        young <- y[, test + 4L, drop = FALSE] - y[, test, drop = FALSE]
        response[[paste0("P12ctrl_", mark)]] <- y[, test, drop = FALSE]
        response[[paste0("P12_", mark)]] <- young
        response[[paste0("interaction_", mark)]] <- response[[mark]] - young
    }
    for (field in lab) response[[field]] <- matrix(bins[[field]], ncol = 1L)
    response
}

# 38q.4  Average pairs within a gene before comparing genes -----------------
# Under unrestricted selection a bin occurs once for every combination
# with the opposite tail. This gives the same mean as equal bin weights.
paired_estimates <- function(selected, test, labels) {
    gene <- sort(unique(selected$gene))
    group <- match(selected$gene, gene)
    n <- tabulate(group)
    chr <- bins$cc[match(gene, bins$gene)]
    stopifnot(setequal(chr, 1:19), all(bins$gene[selected$i + 1L] == selected$gene),
              all(bins$gene[selected$j + 1L] == selected$gene))
    values <- readouts(test)
    results <- list()
    for (key in names(values)) {
        x <- values[[key]]
        high <- rowsum(x[selected$i + 1L, , drop = FALSE], group) / n
        low <- rowsum(x[selected$j + 1L, , drop = FALSE], group) / n
        sides <- list(high = high, low = low, difference = high - low)
        for (side in names(sides)) {
            measured <- sides[[side]]
            means <- pool_mean(measured)
            limits <- genomic_interval(mean_by_omission(means, chr))
            row <- cbind(labels, feature = key, side = side, data.table(genes = length(gene),
                estimate = limits[1], lo = limits[2], hi = limits[3], positive = sum(means > 0),
                negative = sum(means < 0), above1 = sum(means > 1), below1 = sum(means < -1)))
            if (ncol(measured) > 1L) row[, (pool_labels[test]) := as.list(colMeans(measured))]
            results[[paste(key, side)]] <- row
        }
    }
    rbindlist(results, fill = TRUE)
}
effects <- roster <- selection <- list()
for (scope in names(populations)) {
    choices <- if (scope == "all") references else c("ac20", "RNA")
    for (reference in choices) {
        candidates <- tail_pairs(populations[[scope]], reference)
        selection[[paste(scope, reference)]] <- candidates$choices
        methods <- if (scope == "all" && reference %in% c("ac10", "ac20", "RNA"))
            c("unrestricted", "close", "tight") else "unrestricted"
        for (method in methods) {
            screens <- if (method == "unrestricted") 0L else 1:2
            for (screen in screens) {
                key <- paste(scope, reference, method, screen)
                if (screen == 0L) {
                    selected <- candidates$pairs
                    test <- 1:4
                } else {
                    limits <- if (method == "close") close else close / 2
                    comparison <- closest_pair(candidates$pairs, control_values(screen), limits)
                    selection[[key]] <- comparison
                    selected <- comparison$chosen
                    test <- c(3L - screen, 5L - screen)
                    stopifnot(!any(test %in% c(screen, screen + 2L)))
                }
                labels <- data.table(scope, selection = reference, match = method, screen)
                effects[[key]] <- paired_estimates(selected, test, labels)
                roster[[key]] <- cbind(selected[, .(gene, i, j)], labels)
                cat(key, nrow(selected), "pairs in", uniqueN(selected$gene), "genes\n")
            }
        }
    }
}
all_pairs <- rbindlist(roster)
all_pairs[, hi_start := bins$start[i + 1L]]
all_pairs[, lo_start := bins$start[j + 1L]]
all_pairs[, chrom := bins$chrom[i + 1L]]
table <- rbindlist(effects, fill = TRUE)
print(table[selection == "ac20" & scope == "all" & feature %in% c("T", "F") & side == "difference"])
saveRDS(all_pairs, file.path(out, "selection_pairs.rds"))
saveRDS(selection, file.path(out, "local_matching.rds"))
write_precise(table, file.path(out, "local_effects.tsv"))
cat("Saved all ordered pair identities, eligibility and pool effects in", out, "\n")
