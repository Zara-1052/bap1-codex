# 38_gene_contacts/section_38s2_chemistry_figure.R
# Does the age change in 5hmCG reflect more modified CG or a larger share?
# Unit  one mean change across paired genes or one pool contrast
# Inputs  38l2 geography, 38l3 development, 38s1 age intervals and accessible sites
# Outputs  figures/gene_chemistry.pdf and tables/synthesis/gene_*.tsv
# Working directory  research/R
# Rscript 38_gene_contacts/section_38s2_chemistry_figure.R

suppressPackageStartupMessages({library(data.table); library(ggplot2); library(patchwork)})
source("shared/precision.R")
setDTthreads(1L)
tables <- "38_gene_contacts/tables"
folder <- file.path(tables, "synthesis")
figure <- "38_gene_contacts/figures/gene_chemistry.pdf"
development <- fread(file.path(tables, "development.tsv"))
geography <- fread(file.path(tables, "geography.tsv"))
intervals <- fread(file.path(folder, "arm_age_intervals.tsv"))
accessible <- fread(file.path(folder, "arm_accessible.tsv"))
pools <- c("F1", "F2", "M1", "M2")
arms <- c("inside", "rest")
colors <- c(inside = "#70469D", rest = "#087962")
components <- c(H_amount = "#155C95", H_composition = "#903F73")

# 38s2.1  Start with all genes having at least ten CpGs on both sides -------
# The whiskers come from genomic omissions. The hollow marks show each
# sex-by-batch contrast, with replicate suffixes used at P12.
age <- development[test == "all" & metric == "H" & where %in% arms & stage %in% c("P12","adult")]
setnames(age, c("mean", "ge_lo", "ge_hi"), c("effect", "lo", "hi"))
age[, x := as.numeric(stage == "adult") + ifelse(where == "inside", -.182, .182)]
points <- melt(age, id.vars = c("where","stage","x"), measure.vars = pools,
               variable.name = "pair", value.name = "change")
points[, x := x + c(-.097,-.051,.051,.097)[match(pair, pools)]]
age[, anchor := ifelse(where == "inside", pmax(hi, F1, F2, M1, M2) + .15,
                       pmin(lo, F1, F2, M1, M2) - .15)]
stopifnot(nrow(age) == 4L, max(abs(rowMeans(age[, ..pools]) - age$effect)) < 1e-10)
print(age[, .(stage, where, n, effect, lo, hi)])
cat("What a pool interval would show for the age difference\n")
print(intervals[method %in% c("original","sex_adjusted")])
write_precise(age, file.path(folder, "gene_age.tsv"))
write_precise(points, file.path(folder, "gene_age_points.tsv"))

# 38s2.2  Use the smaller set with positive M + H in every adult pool -----
# The two bars should add to the net H effect. Their denominator differs
# from the all-gene effect on the left, even for the same age.
parts <- geography[test == "all" & subset == "defined" & arm %in% arms &
                   metric %in% c("T","H","M","F","H_amount","H_composition")]
stopifnot(nrow(parts) == 12L)
adult <- dcast(parts, arm ~ metric, value.var = "mean")
stopifnot(max(abs(adult$H_amount + adult$H_composition - adult$H)) < 1e-10)
print(adult)
bars <- parts[metric %in% names(components)]
bars[, x := as.numeric(arm == "rest") + ifelse(metric == "H_amount", -.145, .145)]
bars[, anchor := mean + .13 * sign(mean)]
write_precise(parts, file.path(folder, "gene_components.tsv"))
write_precise(bars, file.path(folder, "gene_bars.tsv"))

# 38s2.3  Recover the full adult table in the lab brief ---------------------
# For this table the denominator returns to all 2,351 genes. Restricting
# both arms to ATAC peaks changes eligibility and also the selected sites.
brief <- dcast(development[test == "all" & stage == "adult" & metric %in% c("T","M","H")],
               n + metric ~ where, value.var = "mean")
stopifnot(max(abs(brief$inside - brief$rest - brief$difference)) < 1e-10)
print(brief)
print(accessible[, .(label,n,estimate,lo,hi)])
write_precise(brief, file.path(folder, "gene_brief.tsv"))

# 38s2.4  Plot the measured change and its two components -------------------
style <- theme_minimal(base_size = 11) +
    theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
          plot.title = element_text(face = "bold", size = 12, colour = "#132F46"),
          plot.subtitle = element_text(size = 10, margin = margin(b = 12)),
          legend.position = "bottom", legend.title = element_blank(),
          axis.title.x = element_blank(), plot.margin = margin(8, 14, 8, 8))
age_plot <- ggplot(age, aes(x, effect, colour = where)) +
    geom_hline(yintercept = 0, colour = "#91AAB6") +
    geom_errorbar(aes(ymin = lo, ymax = hi), width = .055, linewidth = .65) +
    geom_point(aes(shape = where), size = 3.1) +
    geom_point(data = points, aes(x, change), shape = 1, stroke = .9, size = 2.3,
               show.legend = FALSE) +
    geom_text(aes(y = anchor, label = sprintf("%+.2f", effect)), fontface = "bold",
              size = 3.3, show.legend = FALSE) +
    scale_colour_manual(values = colors, labels = c("In gain peaks","Rest of gene")) +
    scale_shape_manual(values = c(16,15), labels = c("In gain peaks","Rest of gene")) +
    scale_x_continuous(breaks = 0:1, labels = c("P12", "Adult"), limits = c(-.57,1.57)) +
    scale_y_continuous(breaks = seq(-2,1,.5), limits = c(-2.05,1.03)) +
    labs(title = "A    The gap grows with age", y = "5hmCG change (percentage points)",
         subtitle = sprintf("%s genes with measurements on both sides",
                            format(age$n[1], big.mark = ","))) + style
labels <- ifelse(adult$arm == "inside","In gain peaks","Rest of gene")
term_plot <- ggplot(bars, aes(x, mean, fill = metric)) +
    geom_hline(yintercept = 0, colour = "#91AAB6") +
    geom_col(width = .252) +
    geom_text(aes(y = anchor, label = sprintf("%+.2f", mean), colour = metric),
              size = 3.3, fontface = "bold", show.legend = FALSE) +
    scale_fill_manual(values = components, labels = c("Amount term","Share term")) +
    scale_colour_manual(values = components) +
    scale_x_continuous(breaks = 0:1, labels = sprintf("%s\nNet  %+.2f", labels, adult$H),
                       limits = c(-.56,1.56)) +
    scale_y_continuous(breaks = seq(-2,1,.5), limits = c(-2.05,1.34)) +
    labs(title = "B    What contributes to the adult change?",
         subtitle = sprintf("%s genes with measurable shares in both regions",
                            format(parts$n[1], big.mark = ",")),
         y = "Contribution (percentage points)") + style
change <- intervals[method == "original", estimate]
caption <- sprintf(paste0("A    Open circles show pool contrasts. Bars show 95%% chromosome intervals.",
                   " The gap grew by %+.2f points.\n",
                   "B    The 5hmCG share fell by %.2f points in gains and %.2f elsewhere. ",
                   "The amount term uses 5mCG + 5hmCG."), change, -adult$F[1], -adult$F[2])
page <- (age_plot | term_plot) + plot_annotation(
    title = "5hmCG can rise where its share of modified CG falls",
    subtitle = "Bap1 mutant minus control at CpGs inside H2AK119ub gain peaks and elsewhere in the same gene",
    caption = caption, theme = theme(plot.title = element_text(face = "bold", size = 17, colour = "#132F46"),
        plot.subtitle = element_text(size = 11), plot.caption = element_text(hjust = 0, lineheight = 1.4, size = 9.7),
        plot.margin = margin(15,18,15,18), plot.background = element_rect(fill = "white", colour = NA)))
ggsave(figure, page, width = 12, height = 6.5, device = grDevices::cairo_pdf)
cat("Saved", figure, "and all plotting measurements in", folder, "\n")
