# 38_gene_contacts/section_38k2_paired_changes.R
# Within the same coding span, how does 5hmCG change inside a gain peak?
# Unit  a gene with one inside and one outside estimate under the same rule
# Input  38k1 paired arm means, 38a gene eligibility, size and opposing calls
# Outputs  tables/same_gene_{effects,counts}.tsv, paired_membership.tsv.gz
# Working directory  research/R. Rscript 38_gene_contacts/section_38k2_paired_changes.R

source("38_gene_contacts/scale_data.R")
source("38_gene_contacts/scale_models.R")
out <- gene_table_dir
genes <- readRDS(file.path(out, "genes.rds"))
paired <- readRDS(file.path(out, "paired_genes.rds"))
basic <- c("T", "M", "H", "control_T", "control_H", "S")
typed <- c("F", "amount", "composition", "control_F")
minimum_genes <- 100L

# 38k.5  Pair by gene before taking a difference -----------------------------
# Missing F generally means a zero typed denominator. It should not remove
# an otherwise valid total CG change from the all-gene set.
pair_arms <- function(subset) {
    inside <- subset[arm == "inside"][order(gene)]
    rest <- subset[arm == "rest"][order(gene)]
    stopifnot(identical(inside$gene, rest$gene), !anyDuplicated(inside$gene))
    list(inside = inside, rest = rest)
}
example <- pair_arms(paired[test == "all"])
inside_H <- example$inside$H
outside_H <- example$rest$H
print(c(genes = length(inside_H), inside = mean(inside_H), rest = mean(outside_H),
        gap = mean(inside_H - outside_H)))
print(example$inside[gene == genes[name == "Kirrel3", row_id], .(gene, den, M, H, T, F)])
print(example$rest[gene == genes[name == "Kirrel3", row_id], .(gene, den, M, H, T, F)])

# 38k.6  Count directions and quantify uncertainty over the genome ----------
# Compare inside, outside and the paired gap. A point is one percent of
# all CGs for H, M and T, or one percent of the typed sum for F.
describe_change <- function(y, chromosome) {
    estimate <- mean(y)
    omitted <- vapply(autosomes, function(ch) mean(y[chromosome != ch]), numeric(1))
    limits <- genomic_interval(c(estimate, omitted))
    data.table(mean = estimate, median = median(y), genome_lo = limits["lo"], genome_hi = limits["hi"],
               positive = sum(y > 0), negative = sum(y < 0), higher1 = sum(y > 1), lower1 = sum(y < -1))
}
pool_interval <- function(x) {
    values <- colMeans(x)
    half <- qt(.975, 3L) * sd(values) / 2
    data.table(F1 = values[1], F2 = values[2], M1 = values[3], M2 = values[4], half = half)
}
changes <- counts <- membership <- list()
conditions <- unique(paired[, .(test, fold)])
for (row in seq_len(nrow(conditions))) {
    condition <- conditions[row]
    selected <- paired[condition, on = .(test, fold)]
    comparison <- pair_arms(selected)
    a <- comparison$inside
    b <- comparison$rest
    annotation <- genes[match(a$gene, row_id)]
    filters <- list(all = !is.na(a$T), defined = is.finite(a$F) & is.finite(b$F),
                    long = annotation$width >= 50000L, opposite_calls = annotation$oppose)
    membership[[row]] <- cbind(condition, data.table(gene = a$gene, inside = a$den, rest = b$den),
                               as.data.table(filters))
    for (key in names(filters)) {
        use <- filters[[key]]
        u <- a[use]
        v <- b[use]
        if (nrow(u) < minimum_genes) next
        outcomes <- basic
        if (key == "defined") {
            stopifnot(max(abs(u$amount + u$composition - u$M)) < 1e-8,
                      max(abs(v$amount + v$composition - v$M)) < 1e-8)
            outcomes <- c(basic, typed)
        }
        group <- paste(row, key)
        labels <- cbind(condition, subset = key, n = nrow(u))
        for (outcome in outcomes) {
            for (arm in c("in", "out", "gap")) {
                x <- switch(arm, "in" = u[[outcome]], out = v[[outcome]], gap = u[[outcome]] - v[[outcome]])
                stat <- describe_change(x, u$chrom)
                # This interval is based on four pool contrasts rather
                # than the chromosome deletions. No analogous four-pool
                # estimate exists in the held-out-batch tests.
                if (condition$fold == "all" && paste0(outcome, "0") %in% names(u)) {
                    ids <- paste0(outcome, 0:3)
                    first <- as.matrix(u[, ..ids])
                    second <- as.matrix(v[, ..ids])
                    parts <- switch(arm, "in" = first, out = second, gap = first - second)
                    stopifnot(abs(stat$mean - mean(parts)) < 1e-6)
                    pool <- pool_interval(parts)
                    stat <- cbind(stat, pool[, .(F1, F2, M1, M2)],
                                  pool_lo = stat$mean - pool$half, pool_hi = stat$mean + pool$half)
                }
                changes[[paste(group, outcome, arm)]] <- cbind(labels, arm = arm, outcome = outcome, stat)
            }
        }
        # These descriptive signs are joint across two disjoint arms of
        # the same gene. The measured direction can be very close to zero.
        sign_counts <- data.table(H_up_inside_down_out = sum(u$H > 0 & v$H < 0),
            H_down_inside_up_out = sum(u$H < 0 & v$H > 0),
            both_gain_inside_opposite_out = sum(u$H > 0 & u$M > 0 & v$H < 0 & v$M > 0),
            converse = sum(u$H < 0 & u$M > 0 & v$H > 0 & v$M > 0),
            T_positiveH_positive = sum(u$T > v$T & u$H > v$H),
            T_negativeH_negative = sum(u$T < v$T & u$H < v$H))
        counts[[group]] <- cbind(labels, sign_counts)
    }
}
effects <- rbindlist(changes, fill = TRUE)
print(effects[test == "all" & subset == "defined" & outcome %in% c("H", "F", "T")])
print(rbindlist(counts)[subset == "all"])
write_precise(effects, file.path(out, "same_gene_effects.tsv"))
fwrite(rbindlist(counts), file.path(out, "same_gene_counts.tsv"), sep = "\t")
fwrite(rbindlist(membership), file.path(out, "paired_membership.tsv.gz"), sep = "\t")
cat("Saved all inside, outside and paired estimates in", out, "\n")
