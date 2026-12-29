# 30_loops/section_30i_loop_classes.R
# Are adult loops joining two Polycomb-rich anchors more likely to strengthen?
# Unit  loop for paired classes, arm occurrence for composition, coordinate for sharing
# Inputs  30d current lab calls, 30e alternative choices, 30f anchor states,
#         chromosome resampling method used in the Hi-C interval audit
# Outputs  tables/{panelC,panelF,classes,shared_anchors}.tsv, membership.tsv.gz,
#          figures/class_effects.pdf
# Working directory  research/R. Rscript 30_loops/section_30i_loop_classes.R

source("31_panels/panel_intervals.R")
source("31_panels/overlap_measures.R")
library(ggplot2)
output <- "30_loops/tables"
marks <- fread(file.path(output, "adult_anchor_labels.tsv.gz"))
refits <- fread(file.path(output, "adult_refits.tsv.gz"))
clusters <- fread(file.path(output, "adult_cluster.tsv.gz"))
clusters[, direction := cluster_direction]
lab <- fread(file.path(output, "lab_loops.tsv.gz"))[age == "adult" & mask == "lab"]
rules <- c("finest", "historical", "singleton", "cluster", "old_choice_bed", "lab", "pre_revision")
labels <- c(enh_enh = "Enh–Enh (act)", pro_enh = "Pro–Enh (act)", pro_pro = "Pro–Pro (act)",
            polycomb_polycomb = "Polycomb– Polycomb", both_CTCF = "CTCF– CTCF")
directions <- c(invariant = "non_significant", up = "up_in_mutant", down = "down_in_mutant")
weights <- draw_chromosomes()

# 30i.1  Match each end to its own annotated interval, without duplicating loops
# The four paired type classes are mutually exclusive. A pair of CTCF hits
# is an additional flag and can coincide with any of them.
classify_pairs <- function(pairs, rule) {
    x <- pairs[, .(cluster, chr1, start1, end1, chr2, start2, end2, resolution, direction, logFC, FDR)]
    left <- marks[x, on = .(chrom = chr1, start = start1, end = end1), which = TRUE]
    right <- marks[x, on = .(chrom = chr2, start = start2, end = end2), which = TRUE]
    stopifnot(!anyDuplicated(x$cluster), length(left) == nrow(x), length(right) == nrow(x),
              !anyNA(left), !anyNA(right))
    original <- rule %in% c("historical", "lab", "pre_revision")
    type <- if (original) marks$legacy_type else marks$type
    if (rule == "pre_revision") type <- marks$legacy_before_revision
    ctcf <- if (original) marks$legacy_ctcf else marks$ctcf
    ac <- if (original) marks$legacy_ac else marks$ac
    x[, anchor1_type := type[left]]
    x[, anchor2_type := type[right]]
    x[, anchor1_ac := ac[left]]
    x[, anchor2_ac := ac[right]]
    x[, both_CTCF := ctcf[left] & ctcf[right]]
    x[, enh_enh := anchor1_type == "Active_Enhancer" & anchor2_type == "Active_Enhancer"]
    x[, pro_pro := anchor1_type == "Active_Promoter" & anchor2_type == "Active_Promoter"]
    x[, pro_enh := (anchor1_type == "Active_Enhancer" & anchor2_type == "Active_Promoter") |
                   (anchor2_type == "Active_Enhancer" & anchor1_type == "Active_Promoter")]
    x[, polycomb_polycomb := anchor1_type == "Polycomb" & anchor2_type == "Polycomb"]
    x[, loop_id := paste0("loop_", .I)]
    x[, rule := rule]
    x
}
fine <- classify_pairs(refits[rule == "finest"], "finest")
print(fine[polycomb_polycomb & both_CTCF][1])
print(table(fine$polycomb_polycomb, fine$direction))
print(panel_effect(fine[, .(chrom = chr1, start = start1, end = end1)], fine$polycomb_polycomb,
                   fine$direction == directions[["up"]], weights, match_width = FALSE))

# 30i.2  Count arm occurrences and coordinates separately ----------------------
# Each loop contributes two arm occurrences. A recurring coordinate can be
# shared between classes of loop change. It retains one state label per rule.
panel_c <- panel_f <- sharing <- classes <- memberships <- list()
for (method in rules) {
    pairs <- switch(method, cluster = clusters, lab = lab,
                    pre_revision = refits[rule == "historical"], refits[rule == method])
    named <- if (method == "finest") fine else classify_pairs(pairs, method)
    memberships[[method]] <- named
    arms <- rbind(named[, .(chrom = chr1, start = start1, end = end1, class = anchor1_type, direction)],
                  named[, .(chrom = chr2, start = start2, end = end2, class = anchor2_type, direction)])
    distinct <- unique(arms)
    stopifnot(!anyDuplicated(distinct, by = c(bed_key, "direction")))
    grouped <- distinct[, .(up = any(direction == directions[["up"]]),
                            down = any(direction == directions[["down"]]),
                            invariant = any(direction == directions[["invariant"]])), by = bed_key]
    sharing[[method]] <- data.table(rule = method, arms = nrow(arms), unique_intervals = nrow(grouped),
        gain_loss = sum(grouped$up & grouped$down),
        gain_other = sum(grouped$up & grouped$invariant), loss_other = sum(grouped$down & grouped$invariant))
    for (change in names(directions)) {
        subset <- arms[direction == directions[[change]]]
        positions <- unique(subset)
        groups <- subset[, .(arm_count = .N), by = class]
        coordinates_by_class <- positions[, .(coordinate_count = .N), by = class]
        panel_c[[paste(method, change)]] <- cbind(data.table(rule = method, direction = change,
            loops = nrow(subset) / 2L, occurrences = nrow(subset), coordinates = nrow(positions)),
            merge(groups, coordinates_by_class, by = "class"))
    }

    # 30i.3  Evaluate gain and loss against the remaining tested loops --------
    # Both endpoints share a chromosome. Resampling chromosomes keeps all
    # loops from each chromosome together, including repeated coordinates.
    coordinates <- named[, .(chrom = chr1, start = start1, end = end1)]
    for (category in names(labels)) {
        in_class <- named[[category]]
        lost <- named$direction == directions[["down"]]
        gained <- named$direction == directions[["up"]]
        n <- sum(in_class)
        a <- sum(in_class & lost)
        b <- n - a
        other_hits <- sum(!in_class & lost)
        other_misses <- sum(!in_class & !lost)
        contingency <- matrix(c(a, b, other_hits, other_misses), nrow = 2L, byrow = TRUE)
        panel_f[[paste(method, category)]] <- data.table(rule = method, class = labels[[category]],
            loops = n, gained = sum(in_class & gained), lost = a, below_cutoff = sum(in_class & !gained & !lost),
            both_CTCF = sum(in_class & named$both_CTCF),
            OR_lost = as.numeric(a) * other_misses / (b * as.numeric(other_hits)),
            fisher_p = fisher.test(contingency)$p.value)
        for (change in c("up", "down")) {
            effect <- panel_effect(coordinates, in_class, named$direction == directions[[change]],
                                   weights, match_width = FALSE)
            key <- if (category == "both_CTCF") "ctcf_ctcf" else category
            classes[[paste(method, category, change)]] <- cbind(data.table(rule = method, category = key,
                                                                         direction = change), effect)
        }
    }
}
effects <- rbindlist(classes)
composition <- rbindlist(panel_c)
composition[, percent := 100 * arm_count / occurrences]
fates <- rbindlist(panel_f)
print(fates[class == labels[["polycomb_polycomb"]]])
print(rbindlist(sharing))
fwrite(rbindlist(memberships), file.path(output, "membership.tsv.gz"), sep = "\t")
fwrite(composition, file.path(output, "panelC.tsv"), sep = "\t")
fwrite(fates, file.path(output, "panelF.tsv"), sep = "\t")
fwrite(rbindlist(sharing), file.path(output, "shared_anchors.tsv"), sep = "\t")
fwrite(effects, file.path(output, "classes.tsv"), sep = "\t")

# 30i.4  Display the measured effects and their genomic ranges ----------------
shown <- effects[rule %in% c("finest", "historical", "cluster", "singleton")]
shown[, category := factor(category, levels = c("polycomb_polycomb", "ctcf_ctcf", "pro_pro", "pro_enh", "enh_enh"),
    labels = c("Polycomb pair", "Two CTCF hits", "Promoter pair", "Promoter-enhancer", "Enhancer pair"))]
p <- ggplot(shown, aes(log2OR, category, colour = rule, group = rule)) +
    geom_vline(xintercept = 0, colour = "grey70") +
    geom_errorbar(aes(xmin = lo, xmax = hi), orientation = "y", width = 0,
                  position = position_dodge(width = .68)) +
    geom_point(size = 1.7, position = position_dodge(width = .68)) +
    facet_wrap(~direction, labeller = as_labeller(c(up = "Gained loops", down = "Lost loops"))) +
    scale_colour_manual(values = c(finest = "#166176", historical = "#ae531e",
                                   singleton = "#72499d", cluster = "#57915a")) +
    labs(x = "Log2 odds ratio relative to other loops (95% chromosome range)", y = NULL,
         colour = "Position rule", title = "Which pairs of adult anchors change together?",
         subtitle = "CTCF overlap can coincide with another paired class.") +
    theme_bw(base_size = 11) + theme(legend.position = "bottom")
ggsave("30_loops/figures/class_effects.pdf", p, width = 10, height = 5.7)
cat("Saved arm composition, loop class effects and the class_effects.pdf figure\n")
