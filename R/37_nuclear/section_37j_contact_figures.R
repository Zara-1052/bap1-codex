# 37_nuclear/section_37j_contact_figures.R
# Can a smaller trans preference coexist with a similar increase across ages?
# Unit  one mapped enhancer, lab library or genotype contrast
# Inputs  37b Etv1 groups and 37f–h comparisons
# Outputs  37_nuclear/figures/{lab100,lab25}.pdf and plotting tables in 37_nuclear/tables
# Working directory  research/R. Rscript 37_nuclear/section_37j_contact_figures.R

suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
source("shared/precision.R")
setDTthreads(1L)
out <- "37_nuclear/tables"
figures <- "37_nuclear/figures"
dir.create(figures, showWarnings = FALSE)
studies <- c("lab100", "lab25")
requested <- Sys.getenv("HIC_NUCLEAR_STUDIES", "")
if (nzchar(requested)) studies <- strsplit(requested, ",", fixed = TRUE)[[1]]
groups <- c(strong = "#a54233", weak = "#bc8a36", NC = "#4876a2")
sets <- c("enh_to_enh", "lab_to_lab", "gene_to_gene", "strong_vs_NC_to_enh",
          "etv1_tx_loss_to_enh", "etv1_tx_gain_to_enh", "brd4_tx_loss_to_enh")
terms <- c("Enhancer windows with one another", "Lab domains with one another",
           "Gene-dense windows with one another", "Strong vs NC Etv1 contact groups",
           "Long genes lower in Etv1 KD", "Long genes higher in Etv1 KD", "Long genes lower in Brd4 KD")

# 37j.1  Compare published and reconstructed changes on the same maps ------
# The original figure read a ten-significant-digit export. Save both
# transformations and keep the published precision on this panel.
values <- fread(file.path(out, "public_by_locus.tsv.gz"))
reported <- fread(file.path(out, "enh_loci.tsv.gz"))
day14 <- dcast(values[startsWith(sample, "d14")], locus + group ~ sample, value.var = "balanced_oe_enh")
day14 <- merge(reported[, .(locus, group, d14_log2KD)], day14, by = c("locus", "group"), sort = FALSE)
stopifnot(nrow(day14) == nrow(reported), !anyNA(day14), !anyDuplicated(day14$locus))
to_ten <- function(x) as.numeric(sprintf("%.10g", x))
day14[, measured_full := log2(d14_etv1KD_NovaXP_setA / d14_ctrl_NovaXP_setA)]
day14[, measured := log2(to_ten(d14_etv1KD_NovaXP_setA) / to_ten(d14_ctrl_NovaXP_setA))]
write_precise(day14, file.path(out, "figure_etv1.tsv"))
print(day14[, .(n = .N, max_rounding = max(abs(measured - measured_full))), by = group])
correspondence <- ggplot(day14, aes(d14_log2KD, measured)) +
    geom_abline(slope = 1, intercept = 0, colour = "grey75") +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey60") +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60") +
    geom_point(aes(colour = group), size = 1.7, alpha = .8) +
    scale_colour_manual(values = groups, breaks = names(groups)) +
    coord_cartesian(xlim = c(-.49, .21), ylim = c(-.49, .25)) +
    labs(title = "A   Etv1 response in the public maps", x = "Published log2(KD / control)",
         y = "Recalculated log2(KD / control)", colour = "Fig. 5j") +
    theme_classic(base_size = 11) + theme(legend.position = "bottom")

# 37j.2  Points show all three biological replicates in each lab group ------
# Horizontal lines here are arithmetic means of the plotted fold values.
# Section 37g models the library log ratios and reports geometric means.
for (study in studies) {
    score <- fread(file.path(out, paste0(study, "_contrasts.tsv.gz")))
    samples <- score[omit == "none" & scale == "balanced" & metric == "preference" & contrast == "enh_to_enh"]
    samples[, c("age", "condition", "replicate") := tstrsplit(sample, "_", fixed = TRUE)]
    setorder(samples, age, condition, replicate)
    samples[, at := 3 * (age == "adult") + (condition == "mut")]
    samples[, fold := 2^log2]
    samples[, x := at + seq(-.21, .21, length.out = .N), by = at]
    samples[, mean_fold := mean(fold), by = at]
    stopifnot(all(table(samples$at) == 3L))
    write_precise(samples, file.path(out, paste0("figure_", study, "_samples.tsv")))
    preference <- ggplot(samples, aes(x, fold, colour = condition)) +
        geom_hline(yintercept = 1, colour = "grey65", linetype = "dashed") +
        geom_segment(data = unique(samples, by = "at"),
                     aes(x = at - .28, xend = at + .28, y = mean_fold, yend = mean_fold), linewidth = .8) +
        geom_point(size = 2.4) +
        scale_colour_manual(values = c(ctrl = "#18608a", mut = "#b7462f"), guide = "none") +
        scale_x_continuous(breaks = c(0, 1, 3, 4), labels = c("P13\nControl", "P13\nMutant", "Adult\nControl", "Adult\nMutant")) +
        coord_cartesian(ylim = c(.91, max(2.6, 1.045 * max(samples$fold)))) +
        labs(title = "B   Preference during development", x = NULL, y = "Observed / conditional expected") +
        theme_classic(base_size = 11)

    # 37j.3  Compare P13 and adult estimates with separate intervals --------
    tests <- fread(file.path(out, paste0(study, "_effects.tsv.gz")))
    plot_effects <- tests[metric == "preference" & scale == "balanced" & test %in% c("early", "adult") & contrast %in% sets]
    plot_effects[, label := terms[match(contrast, sets)]]
    plot_effects[, y := c(7.6, 6.6, 5.6, 4.2, 2.55, 1.55, .55)[match(contrast, sets)] + fifelse(test == "early", .15, -.15)]
    stopifnot(nrow(plot_effects) == 14L)
    write_precise(plot_effects, file.path(out, paste0("figure_", study, "_estimates.tsv")))
    interval <- ggplot(plot_effects, aes(percent, y, colour = test)) +
        geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60") +
        geom_hline(yintercept = c(4.94, 3.35), colour = "grey87") +
        geom_segment(aes(x = percent_lo, xend = percent_hi, yend = y), linewidth = .65) +
        geom_point(size = 2.1) +
        scale_y_continuous(breaks = c(7.6, 6.6, 5.6, 4.2, 2.55, 1.55, .55), labels = terms) +
        scale_colour_manual(values = c(early = "#507493", adult = "#993a54"),
                            breaks = c("early", "adult"), labels = c("P13", "Adult")) +
        labs(title = paste("C   Bap1 mutant effect on trans preference at", sub("lab", "", study), "kb"),
             x = "Mutant / control, percent change with 95% interval", y = NULL, colour = NULL) +
        theme_classic(base_size = 11) + theme(legend.position = "bottom")
    composite <- ((correspondence | preference) / interval) + plot_layout(heights = c(1, 1.2)) +
        plot_annotation(caption = paste(
            "A compares the same 195 loci at day 14 after labeling. B and C condition on partner chromosome totals.",
            "The last four rows of C use enhancer partners. Etv1 and Brd4 gene sets use nuclear and ribosome-associated RNA, respectively.",
            sep = "\n"))
    ggsave(file.path(figures, paste0(study, ".pdf")), composite, width = 12, height = 9)
    cat("Saved", study, "with", nrow(samples), "library points in", figures, "\n")
}
