# 39_contact_reviews/section_39f_rerank.R
# Does recalculating every rank after chromosome deletion change the result?
# Unit  opposite contact choices in matched gene contexts
# Inputs  39e positions and weights, 38n DNA and contact assignments
# Outputs  tables/exact.tsv, reranked_omissions.rds, comparison_plot.tsv
#          and figures/fixed_gene_pair.pdf
# Working directory  research/R. Rscript 39_contact_reviews/section_39f_rerank.R

source("39_contact_reviews/partner_data.R")
source("39_contact_reviews/partner_matching.R")
suppressPackageStartupMessages(library(ggplot2))
out <- review_dir
figures <- "39_contact_reviews/figures"
dir.create(figures, showWarnings = FALSE)
study <- partner_population("grid")
d <- study$rows
values <- study$values
prior <- fread(file.path(out, "paired.tsv.gz"))[metric == "rho_gap"]
designs <- list(any = c("lag", "near"), "repeat" = c("lag", "near"),
                strong = c("genes", "lag", "center"), both_strong = c("genes", "lag"))
outcomes <- c("F", "T", "H", "S")

# 39f.1  Omit an entire autosome, then update the weighted rank distribution -
# This set of sensitivity checks has both arms on all 19 chromosomes.
# Unlike omission of raw observations at fixed ranks, removing the mass of
# one chromosome can change every value of the empirical CDF above it.
recomputed <- function(assigned) {
    subset <- assigned$row
    w <- assigned$weight
    chromosome <- d$chrom_id[subset]
    stopifnot(setequal(chromosome, 1:19))
    result <- list()
    for (mark in outcomes) {
        a <- cross_triplet(values, subset, 1L, mark)
        b <- cross_triplet(values, subset, 2L, mark)
        result[[mark]] <- (rerank_one(a, w, chromosome) + rerank_one(b, w, chromosome)) / 2
    }
    result$FminusT <- result$F - result$T
    result
}
records <- omitted <- list()
for (name in names(designs)) for (rule in designs[[name]]) {
    key <- paste(name, rule, sep = "_")
    choices <- readRDS(file.path(out, "paired_weights", paste0(key, ".rds")))$arms
    contrasts <- lapply(choices, recomputed)
    contrasts$difference <- Map("-", contrasts$same, contrasts$other)
    omitted[[key]] <- contrasts
    for (side in names(contrasts)) for (mark in names(contrasts[[side]])) {
        values_by_chromosome <- contrasts[[side]][[mark]]
        fixed <- prior[selection == name & matching == rule & favored == side & target == mark]
        interval <- review_interval(values_by_chromosome)
        stopifnot(nrow(fixed) == 1L, abs(interval[1] - fixed$estimate) < 1e-10)
        records[[paste(key, side, mark)]] <- data.table(selection = name, matching = rule, favored = side,
            target = mark, estimate = interval[1], lower = interval[2], upper = interval[3],
            frozen_lower = fixed$genomic_lo, frozen_upper = fixed$genomic_hi,
            omitting_min = min(values_by_chromosome[-1]), omitting_max = max(values_by_chromosome[-1]))
    }
    cat(name, rule, "joint chemical contrast", review_interval(contrasts$difference$FminusT), "\n")
}
results <- rbindlist(records)
write_precise(results, file.path(out, "exact.tsv"))
saveRDS(omitted, file.path(out, "reranked_omissions.rds"))

# 39f.2  Compare the ordering of partners within the same gene pairs --------
# The double difference tests whether the influence of contact selection
# differs by chemical measurement. Inspect its own interval. Two component
# estimates with opposite signs do not guarantee that it excludes zero.
plot_data <- results[selection == "strong" & matching == "lag" & target %in% c("F", "T", "FminusT")]
plot_data[, direction := factor(favored, levels = c("same", "other", "difference"),
    labels = c("Hi-C favors own gene", "Hi-C favors other gene", "First minus second"))]
plot_data[, readout := factor(target, levels = c("FminusT", "T", "F"),
    labels = c("Share minus total", "Total modified CG", "5hmCG share"))]
print(plot_data[, .(direction, readout, estimate, lower, upper)])
write_precise(plot_data, file.path(out, "comparison_plot.tsv"))
p <- ggplot(plot_data, aes(estimate, readout, colour = readout)) +
    geom_vline(xintercept = 0, linewidth = .4, linetype = 2, colour = "grey50") +
    geom_segment(aes(x = lower, xend = upper, yend = readout), linewidth = .85) +
    geom_point(size = 2.5) +
    facet_wrap(~direction, nrow = 1) +
    scale_colour_manual(values = c("#525F6D", "#B35610", "#00766E")) +
    labs(title = "Does contact preference matter when both gene identities and distance are fixed?",
        subtitle = "P13 control contacts differ by more than 1.5-fold in either direction. Both choices occur in the same 237 focal genes.",
        x = "Rank correlation with the same gene minus the other gene", y = NULL,
        caption = "Points average the two adult DNA batch assignments. Intervals use 19 chromosome omissions and recomputed ranks.") +
    theme_bw(base_size = 11) + theme(legend.position = "none", panel.grid.minor = element_blank(),
                                     panel.grid.major.y = element_blank())
ggsave(file.path(figures, "fixed_gene_pair.pdf"), p, width = 10.5, height = 4)
cat("Saved reranked estimates and plotted intervals in", out, "\n")
