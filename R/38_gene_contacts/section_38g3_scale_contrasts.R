# 38_gene_contacts/section_38g3_scale_contrasts.R
# Does a normal 5hmCG contrast change in the same direction at both scales?
# Unit  a pool's weighted mean, high-minus-low difference or fitted slope
# Inputs  38c/f positions and DNA, 38g2 rank choices, 38a library identities
# Outputs  tables/scale_{change.tsv,libraries.tsv.gz,bounds.tsv,pairs.tsv},
#          scale_membership.tsv.gz and figures/scale_comparison.pdf
# Working directory  research/R. Rscript 38_gene_contacts/section_38g3_scale_contrasts.R
#
# The P20 reference was chosen after inspecting prediction across ages.
# The high-gene subgroup in 38h was investigated after seeing these results.

source("38_gene_contacts/scale_data.R")
source("38_gene_contacts/scale_models.R")
suppressPackageStartupMessages(library(ggplot2))
out <- gene_table_dir
figure_dir <- "38_gene_contacts/figures"
dir.create(figure_dir, showWarnings = FALSE)
material <- scale_materials()
bins <- material$bins
pools <- material$pools
dna <- material$dna
primary <- "ac20"
scopes <- list(all = ranking_scores, shared = two_scores, long = two_scores,
               many_CGs = two_scores, interior = two_scores)

# 38g.10  Work through adult 5hmCG in the main population --------------------
# Sum the high-minus-low weights against the fraction of all CGs measured
# as 5hmCG. A positive result means a larger gap in mutants than in controls.
main_weights <- scale_weights(rank_positions(bins, primary))
within <- main_weights$within[, "contrast"]
between <- main_weights$between[, "contrast"]
bin_profiles <- data.table(pools, within = as.vector(crossprod(within, dna$H)),
                           between = as.vector(crossprod(between, dna$H)))
print(bin_profiles[stage == "adult"])
within_effect <- pool_contrasts(bin_profiles$within)
between_effect <- pool_contrasts(bin_profiles$between)
difference <- pool_contrasts(bin_profiles$within - bin_profiles$between)
print(within_effect)
print(between_effect)
print(difference)
pairing <- split_hydroxy(dna, pools)
print(pairing$pairs)
print(crossprod(within, pairing$terms$adult))
fwrite(pairing$pairs, file.path(out, "scale_pairs.tsv"), sep = "\t")

# 38g.11  Retain all 16 levels for each estimate ----------------------------
# Each call describes a single mark and one signed vector. Compare averaging
# pool-level changes with averaging position-level changes. Use the former
# for sample uncertainty and the latter for the point estimate.
measure_contrast <- function(x, weights, labels, mark, terms) {
    values <- as.vector(crossprod(weights, x))
    models <- pool_contrasts(values)
    young <- rowMeans(x[, 5:8]) - rowMeans(x[, 1:4])
    adult <- rowMeans(x[, 13:16]) - rowMeans(x[, 9:12])
    delta <- cbind(young, adult, adult - young)
    means <- as.vector(crossprod(weights, delta))
    stopifnot(max(abs(means - models$estimate)) < 1e-8)
    estimate <- cbind(labels, mark = mark, data.table(stage = models$stage, estimate = means,
        sample_lo = means - models$radius, sample_hi = means + models$radius,
        df = models$df, amount = NA_real_, composition = NA_real_))
    if (mark == "H") {
        decomposed <- do.call(rbind, lapply(terms, function(v) crossprod(weights, v)))
        stopifnot(max(abs(rowSums(decomposed) - means)) < 1e-8)
        estimate[, c("amount", "composition") := .(decomposed[, 1], decomposed[, 2])]
    }
    libraries <- cbind(labels, mark = mark, data.table(sample_id = pools$sample_id, level = values))
    list(estimate = estimate, libraries = libraries)
}

# 38g.12  Could a common shrinking curve account for each gap on its own? ---
# Use each control position profile in turn and their mean. Compare to the
# distribution across mutant libraries. Joint constraints follow in 38i.
limits_at_age <- function(x, w, labels, mark, age) {
    j <- if (age == "P12") 1:4 else 9:12
    ctrl <- x[, j]
    pooled <- single_bound(rowMeans(ctrl), w)
    limits <- apply(ctrl, 2, single_bound, w = w)
    mutant <- as.vector(crossprod(w, x[, j + 4L]))
    interval <- data.table(stage = age, control = sum(w * rowMeans(ctrl)), mutant = mean(mutant),
        mut_min = min(mutant), mut_max = max(mutant), pooled_low = pooled[1], pooled_high = pooled[2],
        min_low = min(limits[1, ]), max_high = max(limits[2, ]),
        low_mean = mean(limits[1, ]), high_mean = mean(limits[2, ]))
    for (side in c("low", "high")) {
        interval[, (paste0(side, "_", 1:4)) := as.list(limits[side, ])]
    }
    cbind(labels, mark = mark, interval)
}

# 38g.13  Repeat the same comparisons under different position choices -------
# Within-minus-between is evaluated in each library before fitting the
# interaction. Its sampling variance retains the covariance between scales.
compare_scales <- function(rows, measurements, terms, scope, score) {
    w <- scale_weights(rank_positions(rows, score), shared = scope == "shared")
    effects <- levels <- limits <- list()
    for (scale in names(w)) for (stat in colnames(w[[scale]])) {
        vector <- w[[scale]][, stat]
        used <- vector != 0
        labels <- data.table(scope = scope, reference = score, scale = scale, statistic = stat,
                             bins = sum(used), genes = uniqueN(rows$gene[used]))
        for (mark in names(measurements)) {
            x <- measurements[[mark]]
            key <- paste(scale, stat, mark)
            result <- measure_contrast(x, vector, labels, mark, terms)
            effects[[key]] <- result$estimate
            levels[[key]] <- result$libraries
            if (stat == "contrast" && scale != "within_minus_between" && mark %in% c("H", "F", "T")) {
                for (age in c("P12", "adult")) {
                    limits[[paste(key, age)]] <- limits_at_age(x, vector, labels, mark, age)
                }
            }
        }
    }
    list(effects = rbindlist(effects), libraries = rbindlist(levels), limits = rbindlist(limits))
}
results <- membership <- list()
for (scope in names(scopes)) {
    rows <- scale_population(bins, scope)
    membership[[scope]] <- rows[, ..scale_keys]
    values <- lapply(dna, function(x) x[rows$index, , drop = FALSE])
    terms <- split_hydroxy(values, pools)$terms
    stopifnot(setequal(rows$cc, 1:19))
    for (score in scopes[[scope]]) {
        cat(scope, score, nrow(rows), "bins in", uniqueN(rows$gene), "eligible genes\n")
        results[[paste(scope, score)]] <- compare_scales(rows, values, terms, scope, score)
    }
}
effects <- rbindlist(lapply(results, "[[", "effects"))
libraries <- rbindlist(lapply(results, "[[", "libraries"))
limits <- rbindlist(lapply(results, "[[", "limits"))
print(effects[scope == "all" & reference == primary & mark == "H" & statistic == "contrast"])
write_precise(effects, file.path(out, "scale_change.tsv"))
write_precise(libraries, file.path(out, "scale_libraries.tsv.gz"))
write_precise(limits, file.path(out, "scale_bounds.tsv"))
fwrite(rbindlist(membership, idcol = "scope"), file.path(out, "scale_membership.tsv.gz"), sep = "\t")

# 38g.14  Display the two changes and their paired difference ----------------
# Distinguish sampling intervals from genomic uncertainty. H, F and T
# share CpGs but the denominators differ. Read the three panels separately.
plotted <- effects[scope == "all" & reference == primary & statistic == "contrast" &
                   mark %in% c("H", "T", "F")]
plotted[, scale := factor(scale, levels = c("within_minus_between", "within", "between"),
                          labels = c("Within minus between", "Within genes", "Between genes"))]
plotted[, stage := factor(stage, levels = c("P12", "adult", "interaction"),
                          labels = c("P12", "Adult", "Adult minus P12"))]
plotted[, mark := factor(mark, levels = c("H", "F", "T"),
                         labels = c("5hmCG", "5hmCG share", "Total modified CG"))]
write_precise(plotted, file.path(out, "scale_comparison_plot.tsv"))
p <- ggplot(plotted, aes(estimate, scale, colour = scale)) +
    geom_vline(xintercept = 0, colour = "grey60", linetype = 2) +
    geom_segment(aes(x = sample_lo, xend = sample_hi, yend = scale), linewidth = .8) +
    geom_point(size = 2.5) +
    facet_grid(mark ~ stage) +
    scale_colour_manual(values = c("#555555", "#0C665C", "#87452F")) +
    labs(title = "Do the same positions predict the same DNA response at both scales?",
         subtitle = "Ranked by normal P20 H3K27ac. Bars show nominal 95% intervals over DNA pools.",
         x = "Mutant minus control change in the high-minus-low gap (percentage points)", y = NULL) +
    theme_bw(base_size = 11) +
    theme(legend.position = "none", panel.grid.minor = element_blank(), strip.text.y = element_text(angle = 0))
ggsave(file.path(figure_dir, "scale_comparison.pdf"), p, width = 10.5, height = 6.5)
cat("Saved weighted contrasts, individual library values, limits and the figure table in", out, "\n")
