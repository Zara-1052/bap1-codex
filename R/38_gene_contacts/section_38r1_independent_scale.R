# 38_gene_contacts/section_38r1_independent_scale.R
# Can a separate calculation recover the size, uncertainty and limits of the two gaps?
# Unit  a gene or position ranked independently from the 38f input tables
# Inputs  38a pools, 38c grid, 38f scale cohort and reference signals
# Outputs  scale_review/{weights.rds,pools.tsv,libraries.tsv.gz,effects.tsv,ranges.tsv}
# Working directory  research/R. Rscript 38_gene_contacts/section_38r1_independent_scale.R
#
# This reimplements the independent review, whose authors had seen the
# principal results before choosing the checks. No additional animals enter.

source("38_gene_contacts/review_scale.R")
out <- "38_gene_contacts/scale_review"
dir.create(out, showWarnings = FALSE)
data <- review_inputs()
d <- data$positions
terms <- two_orders(data$values, data$pairs)
references <- c("ac20", "P21ratio")
control_scores <- c("P21_input", "P21_IP")
populations <- list(all = d, shared = d, many_CGs = d[n >= 25L], interior = d[exp(log_tss) >= 20000],
                    long = d[bin_count >= 20L])

# 38r.1  Check the geometry of the allowable range on a small tied example --
# Each consecutive gap either vanishes or stays unchanged at an extreme.
# Enumerate all possibilities and compare the integrated quantile formula.
x <- c(1, 3, 6, 0, 3, 5, 9)
w <- c(.2, .4, .4, -.1, -.4, -.3, -.2)
support <- sort(unique(x))
bits <- expand.grid(rep(list(0:1), length(support) - 1L))
results <- apply(bits, 1, function(v) {
    transformed <- c(0, cumsum(v * diff(support)))
    sum(w * transformed[match(x, support)])
})
limits <- transport_limits(x, w)
# The one-dimensional Wasserstein distance is the integrated absolute
# difference of the two weighted cumulative distribution functions.
distance <- sum(diff(support) * abs(vapply(head(support, -1L), function(t) sum(w[x <= t]), numeric(1))))
stopifnot(max(abs(range(results) - limits)) < 1e-12, abs(distance - diff(limits)) < 1e-12)
print(limits)
write_precise(cbind(bits, result = results), file.path(out, "small_example.tsv"))

# 38r.2  Recover levels, contrasts and slopes without stored weights ---------
# Every combination of library and region enters separately. At both ages
# the test uses the mutant-minus-control direction.
rows <- masks <- levels <- bounds <- list()
for (scope in names(populations)) {
    x <- populations[[scope]]
    sizes <- x[, .N, by = gene]
    x <- x[gene %in% sizes[N >= 6L, gene]]
    i <- x$index
    predictors <- if (scope == "all") c(references, control_scores) else references
    for (score in predictors) {
        selection <- review_selection(x, score, shared = scope == "shared")
        if (scope == "all") masks[[score]] <- cbind(x[, .(chrom, start, gene)], reference = score,
            within = selection$within$contrast, between = selection$between$contrast)
        for (scale in names(selection)) for (stat in names(selection[[scale]])) {
            weights <- selection[[scale]][[stat]]
            active <- weights != 0
            for (mark in names(data$values)) {
                key <- paste(scope, score, scale, stat, mark)
                labels <- data.table(scope, reference = score, scale, statistic = stat,
                                    bins = sum(active), genes = uniqueN(x$gene[active]), mark)
                values <- data$values[[mark]][i, ]
                scores <- as.vector(crossprod(weights, values))
                levels[[key]] <- cbind(labels, data.table(sample_id = data$pools$sample_id, level = scores))
                effects <- review_uncertainty(scores, data$pools, data$pairs)
                if (mark == "H") {
                    split <- do.call(rbind, lapply(terms, function(y) crossprod(weights, y[i, ])))
                    stopifnot(max(abs(effects$estimate - rowSums(split))) <= 1e-10)
                    effects[, c("amount", "composition") := list(split[, 1], split[, 2])]
                }
                rows[[key]] <- cbind(labels, effects)

                # 38r.3  Compare weighted quantile bounds for each control --
                if (stat != "contrast" || scale == "within_minus_between" || !mark %in% c("H", "T", "F")) next
                for (age in c("P12", "adult")) {
                    j <- which(data$pools$stage == age & data$pools$condition == "control")
                    individual <- apply(values[, j], 2, transport_limits, signed = weights)
                    pooled <- transport_limits(rowMeans(values[, j]), weights)
                    mutant <- scores[j + 4L]
                    interval <- data.table(stage = age, control = mean(scores[j]), mutant = mean(mutant),
                        mut_min = min(mutant), mut_max = max(mutant), pooled_low = pooled[1], pooled_high = pooled[2],
                        min_low = min(individual[1, ]), max_high = max(individual[2, ]),
                        low_mean = mean(individual[1, ]), high_mean = mean(individual[2, ]))
                    for (side in c("low", "high")) {
                        interval[, (paste0(side, "_", 1:4)) := as.list(individual[side, ])]
                    }
                    bounds[[paste(key, age)]] <- cbind(labels, interval)
                }
            }
        }
        cat(scope, score, nrow(x), "bins and", uniqueN(x$gene), "genes\n")
    }
}
changes <- rbindlist(rows, fill = TRUE)
samples <- rbindlist(levels)
write_precise(changes, file.path(out, "effects.tsv"))
write_precise(samples, file.path(out, "libraries.tsv.gz"))
write_precise(samples[scope == "all" & statistic == "contrast"], file.path(out, "pools.tsv"))
write_precise(rbindlist(bounds), file.path(out, "ranges.tsv"))
saveRDS(rbindlist(masks), file.path(out, "weights.rds"))
print(changes[scope == "all" & reference == "ac20" & statistic == "contrast" & mark == "H"])
cat("Saved independent rankings, effects and quantile bounds in", out, "\n")
