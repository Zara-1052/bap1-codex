# 31_panels/section_31g_adult.R
# Do adult changes in RNA and chromatin coincide with gains or losses of contacts?
# Unit  one tested peak, gene body, TAD or distinct anchor, with a separate hit per target
# Inputs  31f adult units, 31b domains, 31e previous label tests and 31i base-pair effects
# Outputs  tables/adult_{members,estimates,alternatives}.tsv[.gz], figures/{1C,2E}_tested.pdf
# Working directory  research/R. Rscript 31_panels/section_31g_adult.R
#
# This recovers the first corrected overlap analysis. Keep the historical
# positions to isolate the population and mask corrections. Section 31g2
# changes how loop locations were chosen.
source("31_panels/panel_intervals.R")
source("31_panels/overlap_measures.R")
library(ggplot2)
library(patchwork)
folder <- "31_panels/tables"
units <- readRDS(file.path(folder, "adult_units.rds"))
regions <- readRDS(file.path(folder, "panel_regions.rds"))
weights <- readRDS(file.path(folder, "chromosome_weights.rds"))
old <- readRDS("31_panels/historical/sets.rds")
label_history <- fread("31_panels/historical/archive_labels.tsv")
spatial_history <- fread(file.path(folder, "spatial_loops.tsv"))
states <- c("A_cmpt", "B_cmpt", "PC1_up", "PC1_down")
loops <- c("loops_up", "loops_down", "loops_invariant")
domains <- c("TAD_up", "TAD_down")
assays <- c("K27ac", "K27me3", "K119ub", "ATAC", "DEG")

# 31g.1  Track an acetylation gain through its first overlap ------------------
targets <- c(regions$targets$adult$by_bin, list(measured = regions$targets$adult$measured),
             arm_targets(units$loops), setNames(old$loop_targets, paste0("prior_", loops)),
             old$tads[domains])
ac <- units$K27ac
touches_gain <- hits(ac, targets$loops_up)
print(table(ac$up, touches_gain))
print(panel_effect(ac, ac$up, touches_gain, weights))
print(ac[up & touches_gain][1])

# 31g.2  One Boolean per target. An interval can touch several targets --------
members <- rbindlist(units, idcol = "assay", fill = TRUE)
stopifnot(!anyDuplicated(members, by = c("assay", bed_key)))
for (target in names(targets)) {
    members[, (paste0("hit_", target)) := hits(members, targets[[target]])]
}
fwrite(members, file.path(folder, "adult_members.tsv.gz"), sep = "\t")

# 31g.3  Rebuild the archived comparators separately -------------------------
# The old loop colours for chromatin were based on covered bases. All
# other colour values came from fixed label tests, rounded to four decimals.
label_rows <- label_history[TargetSet != "TAD_invariant" & QuerySet != "TAD_invariant",
    .(panel, query = QuerySet, target = TargetSet, archived_log2OR = round(log2OR, 4),
      archived_hits = observed, archived_n = n_query)]
spatial_rows <- spatial_history[, .(panel = "2E", query, target, archived_log2OR = log2OR,
                                    archived_hits, archived_n)]
historical <- rbindlist(list(label_rows, spatial_rows), use.names = TRUE)
stopifnot(!anyDuplicated(historical, by = c("query", "target")))
fwrite(historical, "31_panels/historical/archived_cells.tsv", sep = "\t")

# 31g.4  Measure the effect of each population and masking decision ----------
# Keep all eligible units by default. When testing an association with
# compartments, also restrict to units with measurable PC1. For loops,
# change whether the masks apply before or after merging adjacent anchors.
results <- list()
for (i in seq_len(nrow(historical))) {
    cell <- historical[i]
    name <- strsplit(cell$query, "_", fixed = TRUE)[[1]]
    assay_name <- name[1]
    side <- name[2]
    u <- members[assay == assay_name]
    column <- paste0("hit_", cell$target)
    effect <- panel_effect(u, u[[side]], u[[column]], weights)
    results[[paste(i, "primary")]] <- cbind(cell, spec = "all_tested", effect)
    if (cell$target %in% states) {
        measured <- u[hit_measured == TRUE]
        value <- panel_effect(measured, measured[[side]], measured[[column]], weights)
        results[[paste(i, "measured")]] <- cbind(cell, spec = "measured_only", value)
    }
    if (cell$target %in% loops) {
        prior <- u[[paste0("hit_prior_", cell$target)]]
        value <- panel_effect(u, u[[side]], prior, weights)
        results[[paste(i, "merge")]] <- cbind(cell, spec = "merge_first", value)
    }
}
alternatives <- rbindlist(results)
estimates <- alternatives[spec == "all_tested"]
print(estimates[, .(cells = .N, sign_changes = sum(log2OR * archived_log2OR < 0)), by = panel])
fwrite(alternatives, file.path(folder, "adult_alternatives.tsv"), sep = "\t")
fwrite(estimates, file.path(folder, "adult_estimates.tsv"), sep = "\t")

# 31g.5  Visualize changes in effect and percentage without encoding a P value
# Every cell shows the query percentage and the percentage among other tests.
labels <- c(K27ac = "H3K27ac", K27me3 = "H3K27me3", K119ub = "H2AK119ub", ATAC = "ATAC", DEG = "RNA",
            TAD = "TAD", loops = "Loops", PC1 = "PC1", A = "Control A", B = "Control B")
axis_label <- function(ids) {
    base <- unname(labels[sub("_.*", "", ids)])
    direction <- sub(".*_", "", ids)
    paste0(base, ifelse(direction == "cmpt", "", ifelse(direction == "invariant", " below cutoff",
           ifelse(direction == "up", " higher", " lower"))))
}
block_plot <- function(rows, xorder, yorder) {
    rows <- copy(rows)
    rows[, query := factor(query, levels = rev(yorder))]
    rows[, target := factor(target, levels = xorder)]
    rows[, value := sprintf("%+.2f\n%.1f / %.1f", log2OR, pct, comparison_pct)]
    ggplot(rows, aes(target, query)) +
        geom_tile(aes(fill = log2OR), colour = "white", linewidth = .6) +
        geom_tile(data = rows[archived_log2OR * log2OR < 0], fill = NA, colour = "grey12", linewidth = .8) +
        geom_text(aes(label = value, colour = abs(log2OR) > 2.1), size = 3, lineheight = .95) +
        scale_colour_manual(values = c("FALSE" = "grey10", "TRUE" = "white"), guide = "none") +
        scale_fill_gradient2(low = "#215981", high = "#a44631", mid = "#faf8ef",
                             limits = c(-3, 3), oob = scales::squish, name = "Log2 odds ratio") +
        scale_x_discrete(labels = axis_label, position = "top", expand = c(0, 0)) +
        scale_y_discrete(labels = axis_label, expand = c(0, 0)) +
        theme_minimal(base_size = 10) +
        theme(panel.grid = element_blank(), axis.title = element_blank(), legend.position = "bottom",
              axis.text = element_text(colour = "grey15"))
}
main <- as.vector(outer(c("_up", "_down"), assays, function(a, b) paste0(b, a)))
for (id in c("1C", "2E")) {
    x <- if (id == "1C") c(domains, states) else loops
    y <- if (id == "1C") domains else loops
    p <- block_plot(estimates[panel == id & query %in% main], x, main) /
         block_plot(estimates[panel == id & query %in% y], states, y) +
         plot_layout(heights = c(length(main), length(y)), guides = "collect") +
         plot_annotation(title = if (id == "1C") "Adult changes in TADs and compartments" else
                             "Adult changes at distinct loop anchors",
         subtitle = "Log2 odds ratio above the two overlap percentages (query / other tested regions).",
         caption = "Outlines indicate sign changes from the earlier comparison. Each target is counted separately.")
    p <- p & theme(legend.position = "bottom")
    ggsave(file.path("31_panels/figures", paste0(id, "_tested.pdf")), p, width = 10, height = 9.4)
}
cat("Saved eligible intervals, comparisons and both manuscript panels in 31_panels\n")
