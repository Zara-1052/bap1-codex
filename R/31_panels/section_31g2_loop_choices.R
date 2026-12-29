# 31_panels/section_31g2_loop_choices.R
# Do chromatin and RNA associations depend on how the tested loop was chosen?
# Unit  one tested peak, gene body or unique arm under each position rule
# Inputs  30i loop memberships, 31g corrected adult units and target definitions
# Outputs  tables/loop_associations.tsv, loop_arms.tsv.gz and figures/position_choice.pdf
# Working directory  research/R. Rscript 31_panels/section_31g2_loop_choices.R
source("31_panels/panel_intervals.R")
source("31_panels/overlap_measures.R")
library(ggplot2)
folder <- "31_panels/tables"
membership <- fread("30_loops/tables/membership.tsv.gz")
units <- readRDS(file.path(folder, "adult_units.rds"))
regions <- readRDS(file.path(folder, "panel_regions.rds"))
weights <- readRDS(file.path(folder, "chromosome_weights.rds"))
questions <- fread(file.path(folder, "adult_estimates.tsv"))[panel == "2E"]
methods <- c("historical", "finest", "singleton", "cluster", "old_choice_bed", "lab")
assays <- c("ATAC", "K27ac", "K27me3", "K119ub", "DEG")

# 31g.6  Fix the assay members and reassign only their loop overlaps ---------
# Recompute all categories, even below the loop FDR cutoff. A single
# unique arm can have several flags if it contacts several different partners.
results <- arms <- list()
for (method in methods) {
    current <- membership[rule == method]
    distinct <- unique_arms(current, regions$mask)
    targets <- arm_targets(distinct)
    for (state in names(regions$targets$adult$by_bin)) {
        distinct[, (state) := hits(distinct, regions$targets$adult$by_bin[[state]])]
    }
    arms[[method]] <- distinct
    observed <- list()
    for (assay in assays) {
        d <- units[[assay]]
        observed[[assay]] <- lapply(targets, function(y) hits(d, y))
    }
    for (i in seq_len(nrow(questions))) {
        cell <- questions[i]
        fields <- strsplit(cell$query, "_", fixed = TRUE)[[1]]
        assay <- fields[1]
        side <- fields[2]
        if (assay == "loops") {
            d <- distinct
            flag <- distinct[[cell$target]]
        } else {
            d <- units[[assay]]
            flag <- observed[[assay]][[cell$target]]
        }
        effect <- panel_effect(d, d[[side]], flag, weights)
        results[[paste(method, i)]] <- cbind(data.table(rule = method),
            cell[, .(query, target, archived_log2OR)], effect)
    }
    cat(method, nrow(current), "loops,", nrow(distinct), "distinct clean arms\n")
}
association <- rbindlist(results)
print(association[query == "DEG_down" & target == "loops_down",
                 .(rule, hits, n, comparison_hits, comparison_n, log2OR, lo, hi)])
fwrite(association, file.path(folder, "loop_associations.tsv"), sep = "\t")
fwrite(rbindlist(arms, idcol = "rule"), file.path(folder, "loop_arms.tsv.gz"), sep = "\t")

# 31g.7  Compare positions at a fixed denominator for each query -------------
shown <- association[rule %in% c("historical", "finest", "cluster") &
                     target %in% c("loops_up", "loops_down")]
shown[, query := factor(query, levels = rev(as.vector(outer(c("_up", "_down"), assays,
    function(a, b) paste0(b, a)))))]
names_for_plot <- function(z) {
    z <- sub("^K119ub", "H2AK119ub", z)
    z <- sub("^K27", "H3K27", z)
    z <- sub("^DEG", "RNA", z)
    sub("_down$", " lower", sub("_up$", " higher", z))
}
p <- ggplot(shown, aes(log2OR, query, colour = rule)) +
    geom_vline(xintercept = 0, colour = "grey55") +
    geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, orientation = "y",
                  position = position_dodge(width = .63)) +
    geom_point(position = position_dodge(width = .63), size = 1.8) +
    facet_wrap(~target, labeller = as_labeller(c(loops_up = "Gained loop anchors", loops_down = "Lost loop anchors"))) +
    scale_x_continuous(limits = c(-3.3, 3.3), breaks = -3:3) +
    scale_y_discrete(labels = names_for_plot) +
    scale_colour_manual(values = c(cluster = "#916025", historical = "#757575", finest = "#13617a"),
                        labels = c(cluster = "Component test", historical = "Earlier FDR", finest = "Finest position")) +
    labs(title = "Adult changes near loop anchors", x = "Log2 odds ratio (95% chromosome range)",
         y = NULL, colour = "Position rule") +
    theme_bw(base_size = 11) + theme(legend.position = "bottom", panel.grid.minor = element_blank())
ggsave("31_panels/figures/position_choice.pdf", p, width = 9.5, height = 6.5)
cat("Saved all associations and distinct arms in", folder, "\n")
