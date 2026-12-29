# 31_panels/section_31c_early.R
# Do early changes in chromatin and RNA preferentially overlap compartment shifts?
# Unit  P12 tested peak or gene body, counted once per P13 Hi-C target
# Inputs  31a P12 workbooks, 31b domains and staged gene bodies, historical comparison beds
# Outputs  tables/early_{members,support,variants,estimates}.tsv[.gz] and
#          historical/early_shuffle.tsv, figures/early_effects.pdf
# Working directory  research/R. Rscript 31_panels/section_31c_early.R
source("31_panels/panel_intervals.R")
source("31_panels/overlap_measures.R")
library(ggplot2)
lab <- Sys.getenv("LAB_RS", "/data2/rs_256")
staging <- file.path(lab, "workdir/overlap/runs/261105_P13_HM_in_cmpt/beds")
output <- "31_panels/tables"
paper <- readRDS(file.path(output, "paper_peaks.rds"))$P12
regions <- readRDS(file.path(output, "panel_regions.rds"))
mask <- regions$mask
early_targets <- regions$targets$P13
old_order <- c("A_cmpt_P13", "B_cmpt_P13", "PC1_up_P13", "PC1_down_P13")
marks <- c("K27ac", "K27me3", "K119ub", "DEG")
weights <- draw_chromosomes()
saveRDS(weights, file.path(output, "chromosome_weights.rds"))

# 31c.1  Follow acetylation gains into the comparison with compartment A -------
# 10 kb was the audit's upper width. A longer peak is centered around the
# internal summit, or around its midpoint if the summit extends outside.
acetylation <- unmasked(peak_regions(paper$K27ac, "cap"), mask)
higher <- acetylation[up == TRUE]
other_tests <- acetylation[up == FALSE]
in_A <- hits(acetylation, early_targets$by_bin$A_cmpt_P13)
print(table(acetylation$up, in_A))
print(panel_effect(acetylation, acetylation$up, in_A, weights, ratio_interval = TRUE))
# Inspect a bin lost only when masking a whole merged domain.
lost_in_A <- acetylation[up & in_A & !hits(acetylation, early_targets$old$A_cmpt_P13)]
print(lost_in_A[1])

# 31c.2  Separate population, coordinate and mask changes ---------------------
# Historical consensus sets may omit some of the very peaks called significant.
# All four revised comparisons use tested rows as their own background.
staged <- function(name) unmasked(read_autosomes(file.path(staging, paste0(name, ".bed"))), mask)
sources <- all_members <- feasibility <- effects <- list()
for (mark in marks) {
    if (mark == "DEG") {
        comparison <- original_units <- uncapped <- regions$genes$P13
        consensus <- staged("DEG_all")
    } else {
        comparison <- unmasked(peak_regions(paper[[mark]], "cap"), mask)
        original_units <- unmasked(peak_regions(paper[[mark]], "archive_cap"), mask)
        uncapped <- unmasked(peak_regions(paper[[mark]], "archive_full"), mask)
        consensus <- staged(paste0(mark, "_consensus"))
    }
    stopifnot(!anyDuplicated(comparison, by = bed_key), !any(comparison$up & comparison$down))
    labels <- paste0(mark, c("_up", "_down"))
    queries <- setNames(lapply(labels, staged), labels)
    # The lab resets seed 42 at each assay. One family spans both directions
    # and all four targets. Keep the original estimates as historical.
    old <- test_label_family(queries, early_targets$old[old_order], consensus)
    sources[[mark]] <- old
    members <- comparison[, .(chrom, start, end, up, down)]
    members[, assay := mark]
    members[, measured := hits(members, early_targets$measured)]
    for (target in old_order) {
        members[, (target) := hits(members, early_targets$by_bin[[target]])]
        members[, (paste0("prior_", target)) := hits(members, early_targets$old[[target]])]
    }
    all_members[[mark]] <- members
    for (side in c("up", "down")) {
        name <- paste0(mark, "_", side)
        query <- queries[[name]]
        exact <- sum(same_interval(query, consensus))
        broad <- uncapped[uncapped[[side]]]
        # The staged query agrees with historical coordinate arithmetic.
        stopifnot(sum(original_units[[side]]) == nrow(query),
                  all(same_interval(query, original_units[original_units[[side]]])))
        feasibility[[name]] <- data.table(query = name, archived_n = nrow(query),
            archived_total = nrow(consensus), any_miss = sum(!hits(query, consensus)),
            exact_matches = exact, exact_absent = nrow(query) - exact,
            tested_n = sum(comparison[[side]]), tested_total = nrow(comparison),
            tested_intervals_also_in_archive = sum(same_interval(original_units, consensus)),
            uncapped_n = nrow(broad), uncapped_total = nrow(uncapped),
            uncapped_exact_matches = sum(same_interval(broad, consensus)),
            uncapped_tested_in_archive = sum(same_interval(uncapped, consensus)))
        for (key in old_order) {
            archive <- old[QuerySet == name & TargetSet == key]
            for (spec in c("same_geometry", "same_targets", "bin_mask", "measured")) {
                d <- switch(spec, same_geometry = original_units, measured = members[measured == TRUE], members)
                flag <- switch(spec, same_geometry = hits(d, early_targets$old[[key]]),
                               same_targets = d[[paste0("prior_", key)]], d[[key]])
                value <- panel_effect(d, d[[side]], flag, weights, ratio_interval = TRUE)
                effects[[paste(name, key, spec)]] <- cbind(data.table(query = name, target = key, spec,
                    archived_hits = archive$observed, archived_n = archive$n_query,
                    archived_log2OR = round(archive$log2OR, 4), archived_padj = archive$padj), value)
            }
        }
    }
}
variants <- rbindlist(effects)
setnames(variants, c("comparison_hits", "comparison_n", "comparison_pct", "matched_log2_ratio", "matched_lo", "matched_hi"),
         c("other_hits", "other_n", "other_pct", "matched_log2ratio", "matched_lower_ratio", "matched_upper_ratio"))
variants[, changed_sign := sign(log2OR) != sign(archived_log2OR)]
estimates <- variants[spec == "bin_mask"]
print(estimates[, .(query, target, hits, n, log2OR, matched_log2ratio, changed_sign)])
fwrite(rbindlist(sources), "31_panels/historical/early_shuffle.tsv", sep = "\t")
fwrite(rbindlist(all_members), file.path(output, "early_members.tsv.gz"), sep = "\t")
fwrite(rbindlist(feasibility), file.path(output, "early_support.tsv"), sep = "\t")
fwrite(variants, file.path(output, "early_variants.tsv"), sep = "\t")
fwrite(estimates, file.path(output, "early_estimates.tsv"), sep = "\t")

# 31c.3  Distinguish control membership from movement of PC1 ----------------
# The genomic ranges resample whole autosomes, conditional on the assays.
# They say nothing about how effects would vary in a new litter.
# This block is also sufficient for redrawing from the saved estimate table.
estimates <- fread("31_panels/tables/early_estimates.tsv")
regions_shown <- c(A_cmpt_P13 = "Control A", B_cmpt_P13 = "Control B",
                   PC1_down_P13 = "PC1 decrease", PC1_up_P13 = "PC1 increase")
labels <- c(K27ac_up = "H3K27ac higher", K27ac_down = "H3K27ac lower",
            K27me3_up = "H3K27me3 higher", K27me3_down = "H3K27me3 lower",
            K119ub_up = "H2AK119ub higher", K119ub_down = "H2AK119ub lower",
            DEG_up = "RNA higher", DEG_down = "RNA lower")
early_plot <- ggplot(estimates, aes(x = log2OR, y = query)) +
    geom_vline(xintercept = 0, colour = "grey65") +
    geom_segment(aes(x = lo, xend = hi, yend = query), linewidth = .5, colour = "#205f73") +
    geom_point(size = 2, colour = "#205f73") +
    geom_point(aes(x = archived_log2OR), size = 2, shape = 1, colour = "#bc6136") +
    facet_wrap(~target, scales = "free_x", labeller = as_labeller(regions_shown)) +
    scale_y_discrete(labels = labels) +
    labs(title = "Early chromatin and RNA changes at P13 compartments",
         subtitle = "Filled points use tested rows and mask bins first. Open points show the original calculation.",
         x = "Overlap with target, log2 odds ratio (95% chromosome range)", y = NULL) +
    theme_bw(base_size = 10)
ggsave("31_panels/figures/early_effects.pdf", early_plot, width = 9, height = 6.1)
cat("Saved the P12 and P13 results in", output, "and the early_effects.pdf figure\n")
