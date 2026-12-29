# 06_reported_regions/section_06b_genes_and_gains.R
# Are opposite DNA responses in one gene, and do gains follow H2AK119ub?
# Unit: unique reported interval or historical minimum-q symbol at one age.
# Input: unrounded historical-decoder records reconstructed in 06a.
# Outputs: 06_reported_regions/tables/legacy_{genes,peaks,odds}.tsv,
# paired_symbols.tsv.gz, figures/peak_odds.pdf
# Working directory: research/R
# Rscript 06_reported_regions/section_06b_genes_and_gains.R

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
})
historical <- "06_reported_regions/historical"
tables <- "06_reported_regions/tables"
figures <- "06_reported_regions/figures"
dir.create(figures, recursive = TRUE, showWarnings = FALSE)
cutoff <- 0.05
load_release <- function(stage, panel) readRDS(file.path(historical, paste0(stage, "_", panel, ".rds")))

# 1. The original plotting analysis selected a separate best row per
# modification. Equal symbols can refer to distinct genomic coordinates.
pair_symbols <- function(genes) {
  m <- genes %>% arrange(mc_q) %>% distinct(name, .keep_all = TRUE) %>%
    select(name, mc_chrom = chrom, mc_start = start, mc_end = end, mc_delta, mc_q)
  h <- genes %>% arrange(hmc_q) %>% distinct(name, .keep_all = TRUE) %>%
    select(name, hmc_chrom = chrom, hmc_start = start, hmc_end = end, hmc_delta, hmc_q)
  joined <- inner_join(m, h, by = "name", relationship = "one-to-one") %>%
    mutate(same_interval = mc_chrom == hmc_chrom & mc_start == hmc_start & mc_end == hmc_end)
  stopifnot(nrow(joined) == nrow(m), nrow(joined) == nrow(h))
  joined
}
adult_genes <- load_release("adult", "genes")
adult_symbols <- pair_symbols(adult_genes)
different_loci <- filter(adult_symbols, !same_interval)
print(different_loci %>% select(name, mc_chrom, mc_start, hmc_chrom, hmc_start))
gene_counts <- function(x) {
  both <- x$mc_q < cutoff & x$hmc_q < cutoff
  data.frame(n = nrow(x), n_mc = sum(x$mc_q < cutoff), n_hmc = sum(x$hmc_q < cutoff),
    both = sum(both), m_gain_h_loss = sum(both & x$mc_delta > 0 & x$hmc_delta < 0),
    m_loss_h_gain = sum(both & x$mc_delta < 0 & x$hmc_delta > 0),
    median_dmc = median(x$mc_delta), median_dhmc = median(x$hmc_delta))
}
gene_rows <- symbol_rows <- list()
for (age in c("adult", "P12")) {
  genes <- load_release(age, "genes")
  symbols <- pair_symbols(genes)
  symbol_rows[[age]] <- symbols
  groups <- list(legacy_symbol = symbols, unique_intervals = genes,
                 clean_autosomes = filter(genes, analysis))
  gene_rows[[age]] <- bind_rows(lapply(groups, gene_counts), .id = "mode")
}
gene_summary <- bind_rows(gene_rows, .id = "stage")
print(gene_summary)
data.table::fwrite(gene_summary, file.path(tables, "legacy_genes.tsv"), sep = "\t")
data.table::fwrite(bind_rows(symbol_rows, .id = "stage"), file.path(tables, "paired_symbols.tsv.gz"), sep = "\t")

# 2. In the adult release compare increased 5mCG at gained full peaks to
# the set below the H2AK119ub threshold. Their FDRs concern distinct assays.
adult_peaks <- load_release("adult", "peaks")
increased <- adult_peaks$mc_delta > 0 & adult_peaks$mc_q < cutoff
print(table(adult_peaks$Annotation, increased))

# Conditional odds ratio for a two-by-two table with fixed margins.
# The upper-left cell k has mass proportional to the central
# hypergeometric probability times odds^k. The conditional MLE matches
# its mean to the observed a. Invert the two inclusive tails for the CI.
conditional_odds <- function(a, b, c, d) {
  low <- max(0L, a - d)
  high <- min(a + b, a + c)
  # If both groups have no events the conditional distribution is a
  # single point for every odds ratio. No estimate can be identified.
  if (low == high) return(data.frame(odds = NA_real_, low = 0, high = Inf))
  k <- low:high
  log_base <- dhyper(k, a + c, b + d, a + b, log = TRUE)
  probabilities <- function(log_odds) {
    log_w <- log_base + (k - a) * log_odds
    w <- exp(log_w - max(log_w))
    w / sum(w)
  }
  root <- function(f) exp(uniroot(f, interval = c(-45, 45), tol = 1e-12)$root)
  estimate <- if (a == low) 0 else if (a == high) Inf else
    root(function(theta) sum((k - a) * probabilities(theta)))
  lower <- if (a == low) 0 else root(function(theta) sum(probabilities(theta)[k >= a]) - .025)
  upper <- if (a == high) Inf else root(function(theta) sum(probabilities(theta)[k <= a]) - .025)
  data.frame(odds = estimate, low = lower, high = upper)
}
target <- increased[adult_peaks$Annotation == "K119ub_Up"]
background <- increased[adult_peaks$Annotation == "K119ub_Invariant"]
print(conditional_odds(sum(target), sum(!target), sum(background), sum(!background)))

# 3. Repeat in the two historical populations. Only adults have linked
# full-peak Fold values. The sum of the two typed fractions omits the
# untyped modified calls and should not be used for total modification.
details <- comparisons <- list()
for (age in c("adult", "P12")) {
  all_peaks <- load_release(age, "peaks")
  populations <- list(legacy_intervals = all_peaks, clean_autosomes = filter(all_peaks, analysis))
  for (mode in names(populations)) {
    x <- populations[[mode]]
    for (mark in c("mc", "hmc", "classified_sum")) {
      y <- x[[paste0(mark, "_delta")]]
      typed <- mark != "classified_sum"
      significant <- if (typed) x[[paste0(mark, "_q")]] < cutoff else rep(NA, length(y))
      for (label in sort(unique(x$Annotation))) {
        i <- which(x$Annotation == label)
        u <- y[i]
        details[[length(details) + 1L]] <- data.frame(stage = age, mode, mark, group = label,
          n = length(i), positive = sum(u > 0), negative = sum(u < 0), zero = sum(u == 0),
          mean = mean(u), median = median(u), p10 = unname(quantile(u, .1)), p90 = unname(quantile(u, .9)),
          median_n_cg = median(x$num_contexts[i]), median_coverage = median(x$mean_coverage[i]),
          gain_q05 = if (typed) sum(u > 0 & significant[i]) else NA,
          loss_q05 = if (typed) sum(u < 0 & significant[i]) else NA,
          rho = if (age == "adult") cor(x$Fold[i], u, method = "spearman") else NA,
          same_sign = if (age == "adult") sum(x$Fold[i] * u > 0) else NA)
      }
      if (!typed) next
      for (label in c("K119ub_Up", "K119ub_Down")) {
        for (direction in c(1, -1)) for (require_q in c(TRUE, FALSE)) {
          outcome <- direction * y > 0 & (!require_q | significant)
          target <- outcome[x$Annotation == label]
          ref <- outcome[x$Annotation == "K119ub_Invariant"]
          odds <- conditional_odds(sum(target), sum(!target), sum(ref), sum(!ref))
          comparisons[[length(comparisons) + 1L]] <- data.frame(stage = age, mode, mark, group = label,
              sign = direction, sig = require_q, target_yes = sum(target), target_n = length(target),
              bg_yes = sum(ref), bg_n = length(ref), odds)
        }
      }
    }
  }
}
peak_summary <- bind_rows(details)
odds <- bind_rows(comparisons)
print(filter(odds, stage == "adult", mark == "mc", sig))
data.table::fwrite(peak_summary, file.path(tables, "legacy_peaks.tsv"), sep = "\t", na = "NA")
data.table::fwrite(odds, file.path(tables, "legacy_odds.tsv"), sep = "\t", na = "NA")

# 4. The interval conditions on counts in the contingency table and ignores
# correlation among nearby peaks. P12 tests summits, adults test full peaks.
plot_data <- odds %>% filter(mode == "legacy_intervals", sig) %>%
  mutate(change = paste(if_else(mark == "mc", "5mCG", "5hmCG"), if_else(sign > 0, "increase", "decrease")),
         peak = if_else(group == "K119ub_Up", "Gained", "Lost"),
         region = if_else(stage == "P12", "P12 summits", "Adult full peaks"))
no_events <- plot_data %>% filter(is.na(odds)) %>% distinct(region, change)
p <- ggplot(filter(plot_data, !is.na(odds)), aes(odds, change, colour = peak)) +
  geom_vline(xintercept = 1, colour = "grey55", linetype = 2) +
  geom_pointrange(aes(xmin = low, xmax = high), position = position_dodge(width = .5)) +
  geom_text(data = no_events, aes(x = 2, y = change, label = "No calls in either group"),
            inherit.aes = FALSE, size = 3, colour = "grey35") +
  scale_x_continuous(limits = c(0, NA)) + facet_wrap(~ region) +
  scale_colour_manual(values = c(Gained = "#604897", Lost = "#16745E")) +
  labs(x = "Conditional odds ratio relative to peaks below cutoff (95% CI)", y = NULL,
       colour = "H2AK119ub", title = "DNA calls in the original peak populations",
       subtitle = "Separate tests at each age. Peak definitions differ between ages.") +
  theme_classic(base_size = 11) + theme(legend.position = "bottom")
ggsave(file.path(figures, "peak_odds.pdf"), p, width = 8.5, height = 4.6, device = cairo_pdf)
cat("Saved symbol pairs, interval summaries and odds in", tables, "and figure in", figures, "\n")
