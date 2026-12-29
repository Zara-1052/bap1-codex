# 05_support/section_05d_fix_sensitivity.R
# Could a few already-tested intervals at FIX placements explain the adult result?
# Unit: historical interval with a fitted model. Keep q values fixed when removing overlaps.
# Inputs: 05a placements, 07c historical counts and 08b/e models.
# Outputs: 05_support/tables/tested_{genes,peaks}.tsv and {gene,peak}_consequences.tsv
# Working directory: research/R
# Rscript 05_support/section_05d_fix_sensitivity.R

suppressPackageStartupMessages(library(dplyr))
source("shared/intervals.R")
source("shared/precision.R")
source("shared/pools.R")
tables <- "05_support/tables"
models <- "08_pool_models/historical"
fix <- read.delim(file.path(tables, "patch_placements.tsv")) %>% filter(category == "fix")
read_table <- function(path) data.table::fread(path, data.table = FALSE, na.strings = "NA")
chromosomes <- paste0("chr", 1:19)
cutoff <- .05

# 1. The historical count test used the supplied intervals as written.
# A single base in a FIX placement excludes the entire interval here.
tested <- function(unit) {
  file <- file.path("07_regional_counts/historical", paste0("adult_",unit,"_records.tsv.gz"))
  x <- read_table(file) %>% select(source_idx, chrom, start, end, name, Annotation, new_sites)
  x$bound <- overlaps_bed(x, fix)
  cat(unit, sum(x$bound), "of", nrow(x), "touch FIX alignments\n")
  data.table::fwrite(x[x$bound, ], file.path(tables, paste0("tested_", unit, ".tsv")), sep = "\t")
  x
}
genes <- tested("genes")
peaks <- tested("peaks")

# 2. Retain the earlier q-value family. No new testing occurs after removal.
joint <- read_table("08_pool_models/tables/genes_sex_batch_equivalence.tsv.gz")
genes <- left_join(genes, select(joint, source_idx, edge_opposed, modc_delta,
                   total_inside_q_1, total_above_q_1), by = "source_idx", relationship = "one-to-one")
stopifnot(!anyNA(genes$edge_opposed))
gene_comparison <- bind_rows(lapply(c("all", "exclude_FIX"), function(panel) {
  x <- if (panel == "all") genes else filter(genes, !bound)
  hit <- filter(x, edge_opposed)
  data.frame(panel, n = nrow(x), opposite = nrow(hit), within_one = sum(abs(hit$modc_delta) < 1),
    supported_inside = sum(hit$total_inside_q_1 < cutoff), supported_above = sum(hit$total_above_q_1 < cutoff))
}))
print(gene_comparison)
write_precise(gene_comparison, file.path(tables, "gene_consequences.tsv"))

# 3. Retain a peak in the reference only if it missed the H2AK119ub
# cutoff. Use calls for the odds ratio and raw effects for mean differences.
fit <- read_table(file.path(models, "peaks_sex_batch_models.tsv.gz")) %>%
  filter(method == "edgeR", mark %in% c("mc","hmc","modc"))
compare_groups <- function(x, direction) {
  s <- if (direction == "K119ub_Up") 1 else -1
  aligned <- x$q < cutoff & s * x$beta > 0
  changed <- s * x$delta > 1e-7
  by_group <- function(name) {
    t(vapply(c("all", chromosomes), function(exclude) {
      keep <- x$Annotation == name & x$chrom != exclude
      c(n = sum(keep), called = sum(keep & aligned), positive = sum(keep & changed),
        mean = mean(x$delta[keep]))
    }, numeric(4)))
  }
  target <- by_group(direction)
  ref <- by_group("K119ub_Invariant")
  delta <- target[, "mean"] - ref[, "mean"]
  log_odds <- function(t) log(t[, "called"] / (t[, "n"] - t[, "called"]))
  ratio <- log_odds(target) - log_odds(ref)
  h1 <- chromosome_halfwidth(ratio[-1])
  h2 <- chromosome_halfwidth(delta[-1])
  data.frame(direction, n_target = target[1,"n"], n_ref = ref[1,"n"], n_call = target[1,"called"],
    n_call_ref = ref[1,"called"], n_any = target[1,"positive"], n_any_ref = ref[1,"positive"],
    OR = exp(ratio[1]), lo = exp(ratio[1] - h1), hi = exp(ratio[1] + h1),
    diff = delta[1], diff_lo = delta[1] - h2, diff_hi = delta[1] + h2)
}
results <- list()
for (m in unique(fit$mark)) {
  a <- fit %>% filter(mark == m) %>% select(source_idx, q, beta, delta)
  pairs <- inner_join(peaks, a, by = "source_idx", relationship = "one-to-one")
  stopifnot(nrow(peaks) == nrow(pairs))
  for (label in c("all", "exclude_FIX")) for (direction in c("K119ub_Up", "K119ub_Down")) {
    z <- if (label == "all") pairs else filter(pairs, !bound)
    results[[paste(m, label, direction)]] <- data.frame(label, mark = m, compare_groups(z, direction))
  }
}
peak_comparison <- bind_rows(results)
print(filter(peak_comparison, direction == "K119ub_Up"))
write_precise(peak_comparison, file.path(tables, "peak_consequences.tsv"))
cat("Saved the FIX-overlap exclusions and consequences in", tables, "\n")
