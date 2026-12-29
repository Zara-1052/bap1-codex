# 38_gene_contacts/section_38r2_limits.R
# Can a gene-specific response or a shift in cell proportions fit the gaps?
# Unit  one gene's 5hmCG difference, or a high/low group of positions
# Inputs  38f measurements and the independent ranking in review_scale.R
# Outputs  scale_review/{top_genes,top_summary,mixture_arms,mixture_limits,
#          within_range,chromosome}.tsv and local_curve_weights.rds
# Working directory  research/R. Rscript 38_gene_contacts/section_38r2_limits.R
#
# These are aggregate compatibility checks. They cannot establish that
# any particular cell population shifted or identify a biological mechanism.

source("38_gene_contacts/review_scale.R")
source("38_gene_contacts/scale_models.R")
out <- "38_gene_contacts/scale_review"
dir.create(out, showWarnings = FALSE)
data <- review_inputs()
d <- data$positions
offsets <- c(.01, .001, .05)
references <- c("ac20", "P21ratio")
adult <- data$pairs$adult
control <- rowMeans(data$values$H[, adult$control])
mutant <- rowMeans(data$values$H[, adult$mutant])
pool_ids <- c("F1", "F2", "M1", "M2")

# 38r.4  Compute changes before sorting each gene's positions ----------------
# This review used the last and first floor(n/5) bins from one ascending
# sort. Check for unorientable ties before applying the criterion.
changes <- data$values$H[, adult$mutant] - data$values$H[, adult$control]
colnames(changes) <- pool_ids
ranked <- cbind(d[, .(gene, ac20, chrom)], as.data.table(changes))
setorder(ranked, gene, ac20, chrom)
ranked[, rank := seq_len(.N), by = gene]
ranked[, n := .N, by = gene]
high <- ranked[rank > n - n %/% 5L]
low <- ranked[rank <= n %/% 5L]
stopifnot(all(high$gene == low$gene), all(high$ac20 > low$ac20))
means <- function(x) x[, lapply(.SD, mean), by = gene, .SDcols = pool_ids]
u <- means(high)
v <- means(low)
contrasts <- as.matrix(u[, ..pool_ids]) - as.matrix(v[, ..pool_ids])
z <- cbind(data.table(gene = u$gene), as.data.table(contrasts))
z[, effect := rowMeans(contrasts)]
z[, batch1 := (F1 + M1) / 2]
z[, batch2 := (F2 + M2) / 2]
genes <- ranked[, .(ac20 = mean(ac20), chrom = chrom[1], bins = .N, tail_bins = .N %/% 5L), by = gene]
stopifnot(identical(z$gene, genes$gene))
z <- cbind(z, genes[, !"gene"])
setorder(z, -ac20)
k <- nrow(z) %/% 5L
stopifnot(z$ac20[k] > z$ac20[k + 1L])
write_precise(z[1:k], file.path(out, "top_genes.tsv"))
groups <- list(all = z, top = z[1:k], remaining = z[-(1:k)])
results <- list()
for (name in names(groups)) {
    group <- groups[[name]]
    y <- group$effect
    omissions <- vapply(unique(group$chrom), function(ch) mean(y[group$chrom != ch]), numeric(1))
    interval <- genomic_interval(c(mean(y), omissions))
    per_pool <- colMeans(group[, ..pool_ids])
    half <- qt(.975, 3) * sd(per_pool) / 2
    record <- data.table(group = name, genes = nrow(group), bins = sum(group$bins), bins_per_tail = sum(group$tail_bins),
        mean = mean(y), median = median(y), lo = interval[2], hi = interval[3],
        pool_lo = mean(y) - half, pool_hi = mean(y) + half, positive = sum(y > 0), negative = sum(y < 0),
        both_pos = sum(group$batch1 > 0 & group$batch2 > 0), both_neg = sum(group$batch1 < 0 & group$batch2 < 0))
    results[[name]] <- cbind(record, as.data.table(as.list(per_pool)))
}
top <- rbindlist(results)
print(top)
stopifnot(abs(weighted.mean(top$mean[2:3], top$genes[2:3]) - top$mean[1]) < 1e-10)
write_precise(top, file.path(out, "top_summary.tsv"))

# 38r.5  A different nonexpanding monotone curve for each gene --------------
# Equal tail sizes permit sorting the controls within each gene to obtain
# quantile pairs. A single shared curve is more restrictive. Vary the P21
# offset to check whether its near-zero reference gaps are stable.
ranges <- blocks <- weights <- list()
for (score in references) {
    choices <- if (score == "ac20") NA_real_ else offsets
    for (offset in choices) {
        if (!is.na(offset)) d[, P21ratio := log2((P21_IP_raw + offset) / (P21_input_raw + offset))]
        selected <- review_selection(d, score)$within$contrast
        key <- paste(score, offset)
        weights[[key]] <- selected
        group <- data.table(gene = d$gene, control = control, weight = selected)
        a <- group[weight > 0][order(gene, control)]
        b <- group[weight < 0][order(gene, control)]
        stopifnot(all(a$gene == b$gene))
        gap <- data.table(gene = a$gene, gap = a$control - b$control)
        by_gene <- gap[, .(mu = mean(gap), ceiling = mean(pmax(gap, 0)), floor = mean(pmin(gap, 0))), by = gene]
        limits <- transport_limits(control, selected)
        c <- sum(control * selected)
        m <- sum(mutant * selected)
        stopifnot(abs(c - mean(by_gene$mu)) < 1e-10,
                  abs(c - mean(by_gene$ceiling) - mean(by_gene$floor)) < 1e-10,
                  limits[2] <= mean(by_gene$ceiling) + 1e-10, limits[1] >= mean(by_gene$floor) - 1e-10)
        # Leave the original position ranking fixed for this review.
        omissions <- list()
        for (ch in sort(unique(d$chrom))) {
            reduced <- selected * (d$chrom != ch)
            reduced <- reduced / sum(reduced[reduced > 0])
            upper <- transport_limits(control, reduced)[2]
            cm <- sum(control * reduced)
            mm <- sum(mutant * reduced)
            omissions[[ch]] <- data.table(reference = score, offset = offset, omitted = ch, control = cm,
                                           mutant = mm, shift = mm - cm, upper = upper, excess = mm - upper)
        }
        table <- rbindlist(omissions)
        blocks[[key]] <- table
        change <- genomic_interval(c(m - c, table$shift))
        excess <- genomic_interval(c(m - limits[2], table$excess))
        ranges[[key]] <- data.table(reference = score, offset = offset, control = c, mutant = m,
            shift = change[1], shift_lo = change[2], shift_hi = change[3], low = limits[1], high = limits[2],
            excess = excess[1], excess_lo = excess[2], excess_hi = excess[3], min_omit = min(table$excess),
            max_omit = max(table$excess), variable_min = mean(by_gene$floor), variable_max = mean(by_gene$ceiling),
            variable_affine_max = mean(pmax(by_gene$mu, 0)))
    }
}
print(rbindlist(ranges))
write_precise(rbindlist(ranges), file.path(out, "within_range.tsv"))
write_precise(rbindlist(blocks), file.path(out, "chromosome.tsv"))
saveRDS(weights, file.path(out, "local_curve_weights.rds"))

# 38r.6  How large a two-class mixture change would be necessary? ------------
# Within each aggregate, H and M and everything else must remain
# nonnegative. Given fixed component profiles, these constraints imply
# a lower bound on the common change in mixture fraction.
d <- data$positions
d[, P21ratio := log2((P21_IP_raw + .01) / (P21_input_raw + .01))]
parts <- list()
for (score in references) {
    selection <- review_selection(d, score)
    for (scale in c("between", "within")) for (tail in c("high", "low")) {
        w <- selection[[scale]][[tail]]
        h <- as.vector(crossprod(w, data$values$H))
        methyl <- as.vector(crossprod(w, data$values$M))
        categories <- list(H = h, M = methyl, other = 100 - h - methyl)
        for (category in names(categories)) {
            value <- categories[[category]]
            start <- mean(value[adult$control])
            after <- mean(value[adult$mutant])
            parts[[paste(score, scale, tail, category)]] <- data.table(reference = score, scale, tail,
                category, control = start, mutant = after, delta = after - start, ratio = start / abs(after - start))
        }
    }
}
arms <- rbindlist(parts)
limits <- profiles <- list()
for (label in c(references, "both")) {
    x <- if (label == "both") arms else arms[reference == label]
    positive <- min(x$ratio[x$delta > 0])
    negative <- min(x$ratio[x$delta < 0])
    lower <- 1 / (positive + negative)
    p <- positive * lower
    stopifnot(0 <= p, p <= 1 - lower)
    class0 <- x$control - p * x$delta / lower
    class1 <- x$control + (1 - p) * x$delta / lower
    prediction <- (1 - p - lower) * class0 + (p + lower) * class1
    stopifnot(min(class0, class1) >= -1e-9, max(class0, class1) <= 100 + 1e-9,
              max(abs(prediction - x$mutant)) < 1e-9)
    profiles[[label]] <- cbind(scope = label, x, p, class0, class1, prediction)
    limits[[label]] <- data.table(reference = label, min_positive_ratio = positive,
        min_negative_ratio = negative, required_shift_points = 100 * lower)
}
print(rbindlist(limits))
write_precise(arms, file.path(out, "mixture_arms.tsv"))
write_precise(rbindlist(limits), file.path(out, "mixture_limits.tsv"))
write_precise(rbindlist(profiles), file.path(out, "mixture_examples.tsv"))
cat("Saved local and mixture compatibility calculations in", out, "\n")
