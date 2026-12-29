# 41_development/section_41g_signal.R
# Does Bap1 loss reduce the separation of early and late regulatory sites?
# Unit: a log2 ratio of mean window signals within one biological library.
# Inputs: 41e–f labeled sites and measurements, 02a track and batch labels.
# Outputs: 41_development/tables/{frank,zic}_{tracks,contrasts,interactions}.tsv.gz
# and the exact row indices for each external comparison.
# Working directory: research/R
# Rscript 41_development/section_41g_signal.R

suppressPackageStartupMessages(library(dplyr))
source("41_development/developmental_sets.R")
source("shared/age_effects.R")
source("shared/precision.R")
tables <- "41_development/tables"
tracks <- primary_tracks()
windows <- c("core","near","local","regional")
data.table::setDTthreads(2L)
read_window <- function(panel, name) readRDS(file.path(tables,panel,paste0(name,".rds")))

# 1. Compare the same genomic sets in every library. The primary example
# uses the two normal H3K27ac classes with measurements in ±500 bp.
frank <- read_window("frank","anchors")
early <- which(frank$clean & frank$distal & frank$ac_class == "Early")
late <- which(frank$clean & frank$distal & frank$ac_class == "Late")
ac <- filter(tracks, mark == "ac")
near <- read_window("frank","near")
stopifnot(all(near$index_anchor == seq_len(nrow(frank)) - 1L))
sample_signal <- as.matrix(near[ac$track])
early_mean <- colMeans(sample_signal[early, ])
late_mean <- colMeans(sample_signal[late, ])
preference <- log2(late_mean / early_mean)
print(data.frame(track = ac$track, early_mean, late_mean, preference))

# 2. A smaller preference in adults can reflect weaker late activity or
# stronger early activity. Inspect the two means above before the ratio.
# The stage interaction is the adult effect minus the P12 effect.
ac_effect <- track_effects(as.matrix(preference), ac)
print(ac_effect)

# 3. Compare window sizes and labeled subsets. At ±500 bp also rank over
# every mapped autosomal reference center, or log before averaging.
signal_by_class <- function(measured, sets, window) {
  y <- as.matrix(measured[tracks$track])
  if (window == "near") {
    ranks <- apply(y, 2, rank, ties.method = "average") / nrow(y)
    logged <- log2(y + .25)
  }
  pair_signal <- function(pair) {
    i <- pair$early
    j <- pair$late
    early_signal <- colMeans(y[i, , drop = FALSE])
    late_signal <- colMeans(y[j, , drop = FALSE])
    stopifnot(all(early_signal > 0), all(late_signal > 0))
    scores <- list(log2_ratio = log2(late_signal / early_signal))
    if (window == "near") {
      scores$rank_pp <- 100 * (colMeans(ranks[j, ]) - colMeans(ranks[i, ]))
      scores$mean_log <- colMeans(logged[j, ]) - colMeans(logged[i, ])
    }
    bind_rows(lapply(scores, function(value) {
      data.frame(window, n_early = length(i), n_late = length(j), track = tracks$track,
                 early_signal, late_signal, value, row.names = NULL)
    }), .id = "method")
  }
  bind_rows(lapply(sets, pair_signal), .id = "subset")
}

# 4. The unit for uncertainty remains the library, even for groups with
# thousands of elements. Fit all endpoints sharing a design together.
for (panel in c("frank","zic")) {
  anchors <- read_window(panel,"anchors")
  sets <- developmental_sets(anchors, panel)
  saveRDS(sets, file.path(tables, panel, "sets.rds"))
  by_window <- list()
  for (window in windows) {
    measured <- read_window(panel, window)
    stopifnot(all(measured$index_anchor == seq_len(nrow(anchors)) - 1L))
    by_window[[window]] <- signal_by_class(measured, sets, window)
    cat(panel, window, length(sets), "comparisons\n")
  }
  libraries <- bind_rows(by_window) %>% mutate(panel = panel, .before = 1)
  header <- libraries %>% filter(track == tracks$track[1]) %>%
    select(panel, subset, window, n_early, n_late, method)
  stopifnot(all(libraries$track == rep(tracks$track, nrow(header))))
  values <- matrix(libraries$value, nrow = nrow(tracks), dimnames = list(tracks$track,NULL))
  fitted <- track_effects(values, tracks)
  result <- bind_cols(header[rep(seq_len(nrow(header)), length.out = nrow(fitted)), ], fitted)
  contrasts <- result %>% filter(!startsWith(age, "adult_minus_")) %>% rename(stage = age)
  interactions <- result %>% filter(startsWith(age, "adult_minus_")) %>%
    mutate(younger_stage = sub("^adult_minus_", "", age)) %>%
    select(panel, subset, window, n_early, n_late, mark, younger_stage, method, delta, se, df, lo, hi, p)
  print(filter(interactions, mark == "ac", window == "near", method == "log2_ratio") %>%
          select(subset, n_early, n_late, delta, lo, hi))
  write_precise(libraries, file.path(tables,paste0(panel,"_tracks.tsv.gz")))
  write_precise(contrasts, file.path(tables,paste0(panel,"_contrasts.tsv.gz")))
  write_precise(interactions, file.path(tables,paste0(panel,"_interactions.tsv.gz")))
}
cat("Signal summaries and genotype contrasts in", tables, "\n")
