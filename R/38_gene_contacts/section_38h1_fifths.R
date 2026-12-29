# 38_gene_contacts/section_38h1_fifths.R
# Is the local change concentrated in the most acetylated genes?
# Unit  one gene's change in its high-minus-low difference, in points
# Inputs  38f measured bins, 38g rank and pool definitions
# Outputs  tables/scale_genes.rds, scale_fifths.tsv, scale_fifths_terms.tsv,
#          fifth_assignments.tsv.gz, fifth_profiles/ and figures/gene_fifths.pdf
# Working directory  research/R. Rscript 38_gene_contacts/section_38h1_fifths.R
#
# This subdivision followed inspection of the high-versus-low contrast.
# The top group is exploratory. Its gene count includes only observed genes.

source("38_gene_contacts/scale_fifths.R")
suppressPackageStartupMessages(library(ggplot2))
out <- gene_table_dir
profiles <- file.path(out, "fifth_profiles")
dir.create(profiles, showWarnings = FALSE)
figure_dir <- "38_gene_contacts/figures"
dir.create(figure_dir, showWarnings = FALSE)
material <- scale_materials()
bins <- material$bins
dna <- material$dna
pools <- material$pools
signals <- c("ac20", "P21ratio", "c_adult_ac", "d_adult_ac", "d_adult_ub", "d_adult_atac", "RNA_diff")
terms <- split_hydroxy(dna, pools)$terms$adult
gene_rank <- gene_fifths(bins)
panel <- gene_rank$genes
index <- gene_rank$index

# 38h.1  A gene's rank and a position's rank play different roles -----------
# Make five ordered groups from each normal reference. We can use one to
# group the genes while the other selects the two tails inside each gene.
print(panel[, .(genes = .N, bins = sum(bins), per_tail = sum(bins %/% 5L)), by = ac20_q][order(ac20_q)])
print(table(P20 = panel$ac20_q, P21 = panel$P21ratio_q))
write_precise(panel, file.path(out, "fifth_assignments.tsv.gz"))
main_weights <- local_weights(bins, index, "ac20")
main <- per_gene_values(dna, index, main_weights)
high_group <- panel$ac20_q == 5L
high_gene_H <- main$H$difference[high_group, , drop = FALSE]
print(pool_contrasts(colMeans(high_gene_H)))
print(summary(rowMeans(high_gene_H[, 13:16] - high_gene_H[, 9:12])))

# 38h.2  One complete record per gene ---------------------------------------
# Include changes at both ends. A positive gap need not mean an increase
# at either end, as the example genes in 38g1 illustrate.
gene_contrasts <- function(levels, w, local_score, mass) {
    table <- copy(panel)
    for (mark in names(levels)) {
        y <- levels[[mark]]
        adult <- y$difference[, 13:16] - y$difference[, 9:12]
        result <- list(rowMeans(adult), rowMeans(adult[, c(1, 3)]), rowMeans(adult[, c(2, 4)]),
                       rowMeans(y$difference[, 5:8]) - rowMeans(y$difference[, 1:4]),
                       rowMeans(y$high[, 13:16] - y$high[, 9:12]),
                       rowMeans(y$low[, 13:16] - y$low[, 9:12]))
        columns <- paste0(mark, c("", "_b1", "_b2", "_P12", "_high", "_low"))
        table[, (columns) := result]
    }
    pieces <- by_gene_sum(terms * w[, "gap"], index)
    table[, c("amount", "composition") := .(pieces[, 1], pieces[, 2])]
    stopifnot(max(abs(table$amount + table$composition - table$H)) < 1e-10)
    for (signal in signals) {
        change <- as.vector(by_gene_sum(bins[[signal]] * w[, "gap"], index))
        set(table, j = paste0("local_", signal), value = change)
    }
    table[, local := local_score]
    set(table, j = "mass", value = mass)
    table
}

# 38h.3  What is uncertain over pools and over positions in the genome? ------
# Keep these interval types separate. The sign counts describe individual
# point estimates, without a per-gene significance filter.
summarize_fifth <- function(values, group, labels, mark) {
    x <- values[group, , drop = FALSE]
    genes <- panel[group]
    effects <- pool_contrasts(colMeans(x))
    young <- rowMeans(x[, 5:8]) - rowMeans(x[, 1:4])
    adult <- x[, 13:16] - x[, 9:12]
    old <- rowMeans(adult)
    batch1 <- rowMeans(adult[, c(1, 3)])
    batch2 <- rowMeans(adult[, c(2, 4)])
    values_by_age <- list(P12 = young, adult = old, interaction = old - young)
    estimates <- list()
    for (age in names(values_by_age)) {
        y <- values_by_age[[age]]
        interval <- genomic_interval(mean_by_omission(y, genes$cc))
        fit <- effects[stage == age]
        stopifnot(abs(interval["value"] - fit$estimate) < 1e-10)
        row <- data.table(mark = mark, stage = age, genes = nrow(genes), bins = sum(genes$bins),
            mean = interval["value"], lo = interval["lo"], hi = interval["hi"],
            pool_lo = fit$estimate - fit$radius, pool_hi = fit$estimate + fit$radius,
            median = median(y), positive = sum(y > 0), negative = sum(y < 0),
            above_1 = sum(y > 1), below_minus_1 = sum(y < -1))
        if (age == "adult") {
            row[, both_pos := sum(batch1 > 0 & batch2 > 0)]
            row[, both_neg := sum(batch1 < 0 & batch2 < 0)]
            row[, c("F1", "F2", "M1", "M2") := as.list(colMeans(adult))]
        }
        estimates[[age]] <- cbind(labels, row)
    }
    rbindlist(estimates, fill = TRUE)
}

# 38h.4  Separate the source of the ranking from its weighting ---------------
# Fifth zero summarizes all genes. Here "bins" means all qualifying
# positions before taking the tails. The per-tail counts are in 38h.1.
summary_rows <- genes_by_method <- chemical_terms <- list()
components <- c("amount", "composition", "H_high", "H_low", "T_high", "T_low", "F_high", "F_low",
                paste0("local_", signals))
for (local_score in two_scores) for (mass in c("equal", "per_CG")) {
    method <- paste(local_score, mass, sep = "_")
    weights <- local_weights(bins, index, local_score, mass)
    values <- per_gene_values(dna, index, weights)
    combined <- gene_contrasts(values, weights, local_score, mass)
    genes_by_method[[method]] <- combined
    saveRDS(list(weights = weights, levels = values), file.path(profiles, paste0(method, ".rds")))
    for (gene_score in two_scores) for (fifth in 0:5) {
        q <- panel[[paste0(gene_score, "_q")]]
        keep <- fifth == 0L | q == fifth
        key <- paste(method, gene_score, fifth)
        labels <- data.table(gene_rank = gene_score, local = local_score, mass = mass, fifth = fifth)
        for (mark in names(values)) {
            y <- values[[mark]]$difference
            summary_rows[[paste(key, mark)]] <- summarize_fifth(y, keep, labels, mark)
        }
        chemical_terms[[key]] <- cbind(labels, genes = sum(keep),
            combined[keep, lapply(.SD, mean), .SDcols = components])
    }
    cat("Computed", method, "for", nrow(combined), "genes\n")
}
gene_table <- rbindlist(genes_by_method)
fifths <- rbindlist(summary_rows)
separation <- rbindlist(chemical_terms)
saveRDS(gene_table, file.path(out, "scale_genes.rds"))
write_precise(fifths, file.path(out, "scale_fifths.tsv"))
write_precise(separation, file.path(out, "scale_fifths_terms.tsv"))
print(fifths[mark == "H" & stage == "adult" & mass == "equal" & local == "ac20" & gene_rank == "ac20"])
print(separation[gene_rank == "ac20" & local == "ac20" & mass == "equal" & fifth == 5])

# 38h.5  Draw the local contrast across ordered groups ----------------------
# Each point compares positions from *the same genes*. A change in group
# average cannot establish that the local effects differ at fixed activity.
plot <- fifths[gene_rank == "ac20" & local == "ac20" & mass == "equal" &
               fifth > 0 & mark %in% c("H", "F", "T") & stage %in% c("adult", "P12")]
plot[, measure := factor(mark, levels = c("H", "F", "T"),
                         labels = c("5hmCG", "5hmCG share", "Total modified CG"))]
write_precise(plot, file.path(out, "gene_fifths_plot.tsv"))
position <- position_dodge(width = .4)
p <- ggplot(plot, aes(fifth, mean, colour = stage, group = stage)) +
    geom_hline(yintercept = 0, colour = "grey50", linewidth = .4) +
    geom_errorbar(aes(ymin = pool_lo, ymax = pool_hi), width = .15, position = position) +
    geom_point(aes(shape = stage), position = position, size = 2.4) +
    facet_wrap(~measure, nrow = 1) +
    scale_x_continuous(breaks = 1:5) +
    scale_colour_manual(values = c(P12 = "#145D8C", adult = "#9D3426")) +
    labs(title = "Does the local difference depend on a gene's normal acetylation?",
         subtitle = "Each point averages genes. Bars show nominal 95% intervals over DNA pools.",
         x = "Gene fifth by mean P20 H3K27ac (1 lowest, 5 highest)",
         y = "Change in the high-minus-low gap\n(mutant minus control, percentage points)",
         colour = "DNA age", shape = "DNA age") +
    theme_bw(base_size = 11) +
    theme(panel.grid.minor = element_blank(), legend.position = "bottom")
ggsave(file.path(figure_dir, "gene_fifths.pdf"), p, width = 9, height = 5)
cat("Saved all strata and local effects in", out, "\n")
