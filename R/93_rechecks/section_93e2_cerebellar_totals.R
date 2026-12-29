# 93_rechecks/section_93e2_cerebellar_totals.R
# How much does the comparison with stable windows change after restoring the study mask?
# Unit    An observed CpG dyad in a 10–11 week whole-cerebellum library
# Inputs  93e1 window labels, 53e,f sequence grid, 56ga02 protected and total strand counts
# Outputs 93_rechecks/tables/cerebellum/ with observed dyads, paired positions and total effects
# From research/R on EC2 run   Rscript 93_rechecks/section_93e2_cerebellar_totals.R

suppressPackageStartupMessages(library(dplyr))
source("53_sequence/word_grid.R")
source("93_rechecks/pool_comparisons.R")
source("shared/precision.R")
out <- "93_rechecks/tables/cerebellum"
dir.create(file.path(out, "observed"), recursive = TRUE, showWarnings = FALSE)
roster <- read.delim("59_cerebellar_dnmt/tables/inputs.tsv")[1:4, ]
roster$lib <- c("flox1", "flox2", "del1", "del2")
stopifnot(identical(roster$sample, paste0("GSM", 1643930:1643933)))
print(roster[c("lib", "sample", "path")])
counts <- setNames(lapply(roster$path, readRDS), roster$lib)
chromosomes <- paste0("chr", 1:19)
screens <- c("11", "12", "21", "22")
groups <- c("all_clean", "gain", "loss", "stable_clean", "stable_wide",
            "stable_typed_wide", "stable_T_clean", "stable_T_wide")
data.table::setDTthreads(1L)

# 93e2.1  Give a measured dyad one vote
# The plus and minus fractions have equal weight if both are observed.
# An absent side contributes no fraction. Preserve the raw counts for checking.
observed_dyads <- function(raw, eligible, words) {
  stopifnot(nrow(raw) == length(eligible), all(raw[, , "m"] <= raw[, , "n"]))
  i <- which(eligible & rowSums(raw[, , "n"] > 0L) > 0L)
  protected <- raw[i, , "m"]
  depth <- raw[i, , "n"]
  percentage <- 100 * protected / depth
  data.frame(position = words$pos[i], code = words$codes[i], shifted = words$shifted[i],
             plus_m = protected[, "plus"], plus_n = depth[, "plus"],
             minus_m = protected[, "minus"], minus_n = depth[, "minus"],
             T = rowMeans(percentage, na.rm = TRUE), paired = rowSums(depth > 0) == 2L,
             strand_gap = percentage[, "plus"] - percentage[, "minus"])
}

# 93e2.2  Index window labels by the first base of the CpG
# Require an identical reciprocal 8-mer, valid sequence codes and an eligible
# window. Only the paired observations enter the strand regressions in 93e3.
measure_chromosome <- function(chr) {
  windows <- readRDS(file.path(out, "windows", paste0(chr, ".rds")))
  words <- read_words(chr)
  exact <- readRDS(file.path("53_sequence/agreement", paste0(chr, ".rds")))
  at <- match(words$pos %/% 500L * 500L, windows$start)
  eligible <- !is.na(at) & exact & words$codes >= 0L & words$shifted >= 0L
  stopifnot(sum(eligible) == sum(windows$exact_big))
  measured <- paired <- exposure <- list()
  for (lib in names(counts)) {
    z <- observed_dyads(counts[[lib]][[chr]], eligible, words)
    z$start <- z$position %/% 500L * 500L
    tile <- match(z$start, windows$start)
    stopifnot(!anyNA(tile), all(is.finite(z$T)), all(z$paired == is.finite(z$strand_gap)))
    measured[[lib]] <- z
    for (screen in screens) {
      for (group in groups) {
        use <- windows[[paste0(group, screen)]][tile]
        exposure[[paste(lib, screen, group)]] <- data.frame(chrom = chr, lib, screen, group,
          sumT = sum(z$T[use]), n = sum(use), windows = n_distinct(tile[use]), pairs = sum(z$paired[use]))
      }
      fit <- windows[[paste0("gain", screen)]][tile] & z$paired
      positions <- z[fit, ]
      positions$screen <- rep(screen, sum(fit))
      positions$lib <- rep(lib, sum(fit))
      paired[[paste(lib, screen)]] <- positions
    }
  }
  if (chr == "chr19") {
    # The example in 59dn02 has only the reverse side observed.
    print(lapply(measured, function(x) filter(x, position == 3429752L)))
  }
  saveRDS(measured, file.path(out, "observed", paste0(chr, ".rds")))
  cat(chr, sum(vapply(measured, nrow, integer(1))), "sparse dyad records\n")
  list(totals = bind_rows(exposure), paired = mutate(bind_rows(paired), chrom = chr))
}
results <- lapply(chromosomes, measure_chromosome)
denominators <- bind_rows(lapply(results, "[[", "totals"))
paired <- bind_rows(lapply(results, "[[", "paired"))
stopifnot(!anyDuplicated(paired[c("chrom", "position", "lib", "screen")]))
write_precise(denominators, file.path(out, "chromosome_totals.tsv"))
write_precise(paired, file.path(out, "paired_gains.tsv.gz"))

# 93e2.3  Compare genotypes after averaging within each library
# The two deletion libraries need not measure the same CpGs. Sum over
# observed dyads first. Equal library weights then avoid letting a deeper
# library determine the genotype mean.
library_means <- function(drop) {
  denominators %>% filter(chrom != drop) %>% group_by(group, screen, lib) %>%
    summarise(drop = drop, windows = sum(windows), paired = sum(pairs), dyads = sum(n),
              percent = sum(sumT) / dyads, .groups = "drop")
}
means <- bind_rows(lapply(c("full", chromosomes), library_means))
stopifnot(all(means$dyads > 0))
print(filter(means, drop == "full", group %in% c("gain", "stable_clean", "stable_T_wide"), screen == "11"))
by_screen <- means %>% group_by(group, drop, screen) %>%
  summarise(control = mean(percent[lib %in% c("flox1", "flox2")]),
            deletion = mean(percent[lib %in% c("del1", "del2")]),
            effect = deletion - control, .groups = "drop")
by_group <- by_screen %>% group_by(group, drop) %>%
  summarise(effect = mean(effect), .groups = "drop")
per_library <- means %>% filter(drop == "full") %>% group_by(group, lib) %>%
  summarise(percent = mean(percent), .groups = "drop")
write_precise(means, file.path(out, "library_omissions.tsv.gz"))
write_precise(per_library, file.path(out, "library_means.tsv"))
write_precise(by_screen, file.path(out, "screen_differences.tsv"))

# 93e2.4  Vary the mask and the DNA definition separately
# Keep the gain windows fixed, and recompute the difference from each
# stable group with the same chromosome excluded from both.
gain <- filter(by_group, group == "gain")
stable <- filter(by_group, grepl("^stable", group))
vs_stable <- stable %>% left_join(gain, by = "drop", relationship = "many-to-one",
                                 suffix = c("", "_gain")) %>%
  transmute(group = paste0("gain_minus_", group), drop, effect = effect_gain - effect)
all_effects <- bind_rows(by_group, vs_stable)
effects <- all_effects %>% group_by(group) %>%
  group_modify(function(d, key) genomic_interval(d$effect[d$drop == "full"], d$effect[d$drop != "full"])) %>%
  ungroup()
print(effects)
write_precise(all_effects, file.path(out, "total_omissions.tsv"))
write_precise(effects, file.path(out, "total_effects.tsv"))
cat("Saved per-library and deletion-minus-control comparisons in", out, "\n")
