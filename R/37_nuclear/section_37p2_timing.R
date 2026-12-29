# 37_nuclear/section_37p2_timing.R
# Does P14 intensity explain the link between enhancement history and adult DNA?
# Unit  normal site-group means, library-level contrasts or fitted genotype effects
# Inputs  37m1/m2 profiles, 37n deciles and 37o endpoint-matched effects
# Outputs  37_nuclear/figures/timing.pdf and four tables/timing_plot_*.tsv files
# Working directory  research/R. Rscript 37_nuclear/section_37p2_timing.R

suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
source("shared/precision.R")
setDTthreads(1L)
out <- "37_nuclear/tables"
figures <- "37_nuclear/figures"
dir.create(figures, showWarnings = FALSE)
reference <- fread(file.path(out, "lineage_timing_balance.tsv.gz"))
strength <- fread(file.path(out, "strength_effects.tsv.gz"))
libraries <- fread(file.path(out, "lineage_timing_libraries.tsv.gz"))
effects <- fread(file.path(out, "midpoint_effects.tsv.gz"))
style <- theme_classic(base_size = 11) + theme(legend.position = "bottom", plot.title = element_text(size = 12))

# 37p2.1  Back-transform the external mean logarithms, including the offset
ref <- reference[regime == "ctrl8_0.15" & score == "timing" & stratified_by == "ctrl8" &
                 measurement %in% c("ctrl4", "ctrl8", "ctrl14")]
ref[, age := c(10L, 14L, 20L)[match(measurement, c("ctrl4", "ctrl8", "ctrl14"))]]
normal <- rbind(ref[, .(age, history = "Later", n = n_high, signal = 2^avg_high - .05)],
                ref[, .(age, history = "Earlier", n = n_low, signal = 2^avg_low - .05)])
write_precise(normal, file.path(out, "timing_plot_reference.tsv"))
a <- ggplot(normal, aes(age, signal, colour = history)) +
    geom_line(linewidth = .85) + geom_point(size = 2.6) +
    scale_x_continuous(breaks = c(10, 14, 20), labels = c("P10", "P14", "P20")) +
    scale_colour_manual(values = c(Later = "#126a7c", Earlier = "#b47710"),
        breaks = c("Later", "Earlier"), labels = sprintf("%s active (n = %s)", c("Later", "Earlier"),
                   format(c(ref$n_high[1], ref$n_low[1]), big.mark = ","))) +
    coord_cartesian(xlim = c(9, 21), ylim = c(0, 1)) +
    labs(title = "A   Normal granule-cell histories", x = "Independent reference age",
         y = "H3K27ac signal (relative)", colour = NULL) + style

# 37p2.2  Preserve all ten stratum-specific ratios and both model intervals
deciles <- strength[panel == "lineage" & method == "ratio" & mark == "ac" & startsWith(subset, "bin") &
                    age %in% c("P12", "adult")]
deciles[, decile := as.integer(sub("bin", "", subset))]
stopifnot(nrow(deciles) == 20L, all(table(deciles$decile) == 2L))
write_precise(deciles, file.path(out, "timing_plot_deciles.tsv"))
b <- ggplot(deciles, aes(decile, delta, colour = age)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey55") +
    geom_ribbon(aes(ymin = lo, ymax = hi, fill = age), colour = NA, alpha = .13) +
    geom_line(linewidth = .85) + geom_point(size = 1.8) +
    scale_x_continuous(breaks = 1:10) +
    scale_colour_manual(aesthetics = c("colour", "fill"), values = c(P12 = "#428dae", adult = "#92455d")) +
    labs(title = "B   Genotype effect on the activity ratio", x = "P14 H3K27ac decile within active sites",
         y = "Mutant effect on log2(later / earlier)", colour = NULL, fill = NULL) + style

# 37p2.3  Plot the underlying DNA pool differences before fitting genotype
pools <- libraries[score == "timing" & stratified_by == "ctrl8" & mark == "core_sum"]
pools[, at := 3L * (stage == "adult") + (condition == "mutant")]
pools[, c("x", "mean") := .(at + seq(-.22, .22, length.out = .N), mean(contrast)), by = at]
stopifnot(nrow(pools) == 16L, all(table(pools$at) == 4L))
write_precise(pools, file.path(out, "timing_plot_pools.tsv"))
c_plot <- ggplot(pools, aes(x, contrast, colour = condition)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey55") +
    geom_segment(data = unique(pools, by = "at"), aes(x = at - .30, xend = at + .30, y = mean, yend = mean)) +
    geom_point(size = 2.5) +
    scale_colour_manual(values = c(control = "#18608a", mutant = "#b7462f"), guide = "none") +
    scale_x_continuous(breaks = c(0, 1, 3, 4), labels = c("P12\nControl", "P12\nMutant", "Adult\nControl", "Adult\nMutant")) +
    coord_cartesian(ylim = c(-13, 31)) +
    labs(title = "C   The DNA contrast changes with age", x = NULL,
         y = "Center 5mCG + 5hmCG\nlater minus earlier (pp)") + style

# 37p2.4  Estimate the strength contrast before and after endpoint matching
paired <- effects[panel == "lineage" & age == "adult" & method == "dna" & strength == "halves" &
                  contrast == "strong_minus_weak" & adjustment %in% c("unweighted", "development") &
                  mark %in% c("core_sum", "focal_hmc")]
paired[, x := (mark == "focal_hmc") + fifelse(adjustment == "unweighted", -.13, .13)]
stopifnot(nrow(paired) == 4L)
write_precise(paired, file.path(out, "timing_plot_matching.tsv"))
d <- ggplot(paired, aes(x, delta, colour = adjustment)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey55") +
    geom_errorbar(aes(ymin = lo, ymax = hi), width = .075, linewidth = .7) + geom_point(size = 2.7) +
    scale_x_continuous(breaks = 0:1, labels = c("Combined CG\nat center", "5hmCG\ncenter minus flank")) +
    scale_colour_manual(values = c(unweighted = "#405875", development = "#b56037"),
                        breaks = c("unweighted", "development"), labels = c("All eligible", "P10 and P20 balanced")) +
    coord_cartesian(xlim = c(-.5, 1.5), ylim = c(-4.65, 3.7)) +
    labs(title = "D   Does P14 explain the shift?", x = NULL, colour = NULL,
         y = "Adult mutant effect\nhigher minus lower P14 (pp)") + style
plot <- ((a | b) / (c_plot | d)) +
    plot_annotation(caption = paste("A shows geometric means after adding and removing 0.05. DNA effects are percentage points (pp).",
       "B and D show 95% model intervals. C shows all four pools per genotype and age before genotype subtraction.",
       sep = "\n"))
ggsave(file.path(figures, "timing.pdf"), plot, width = 12, height = 8)
cat("Saved reference, decile, DNA pool and matching panels in", figures, "\n")
