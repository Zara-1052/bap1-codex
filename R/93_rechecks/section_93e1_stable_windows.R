# 93_rechecks/section_93e1_stable_windows.R
# Why did two reductions disagree on which cerebellar windows were stable?
# Unit    A 500 bp mm10 tile with at least five eligible dyads
# Inputs  01b,c evoC tracks and calls, 45a,l masks and gains, 53e,f sequence grid and agreement
# Outputs 93_rechecks/tables/cerebellum/ with per-window decisions, changed members and screen counts
# From research/R on EC2 run   Rscript 93_rechecks/section_93e1_stable_windows.R

suppressPackageStartupMessages(library(dplyr))
source("53_sequence/word_grid.R")
source("shared/precision.R")
out <- "93_rechecks/tables/cerebellum"
dir.create(file.path(out, "windows"), recursive = TRUE, showWarnings = FALSE)
pools <- read.delim("45_acquisition/tables/libraries.tsv") %>% arrange(offset)
gain_loss <- readRDS("45_acquisition/tables/windows.rds")
screens <- c("11", "12", "21", "22")
chromosomes <- paste0("chr", 1:19)
stable_limit <- 5
minimum <- 5L
print(pools)
stopifnot(!anyDuplicated(gain_loss[c("chrom", "start")]), identical(pools$offset, 0:15))
data.table::setDTthreads(1L)

# 93e1.1  Distinguish two failed grid assumptions
# The count files and the original BigWig release each have a small
# number of common positions absent from the other. The sequence calculation
# used their intersection. Equal row counts alone cannot establish alignment.
observed_in_counts <- function(chr, rows) {
  count_support <- rep(TRUE, rows)
  for (age in c("P12", "adult")) {
    counts <- read_counts(age, chr)
    stopifnot(nrow(counts) == rows, identical(dimnames(counts)[[2]], pools$sample_id[pools$stage == age]))
    count_support <- count_support & rowSums(counts[, , "num_modC"] + counts[, , "num_C"] > 0) == 8L
  }
  count_support
}
check_grid <- function(chr, site, sequence_positions) {
  count <- observed_in_counts(chr, length(site$pos))
  track <- site$common
  grid <- count & track
  stopifnot(identical(site$pos[grid], sequence_positions))
  different <- which(count != track)
  mismatch <- data.frame(chrom = rep(chr, length(different)), position = site$pos[different],
                         count = count[different], track = track[different])
  sizes <- data.frame(chrom = chr, integer_common = sum(count), track_common = sum(track),
                      sequence_common = sum(grid), count_extras = sum(count & !track),
                      track_extras = sum(track & !count))
  list(summary = sizes, mismatch = mismatch, rows = which(grid))
}

# 93e1.2  Decode the same reciprocal-context mask in both bit orders
# The historical byte stream stored the first site in the most significant
# bit. Reversing each byte, including its final zero padding, evaluates
# the other interpretation on exactly the same positions.
bit_order_test <- function(valid) {
  padded <- c(valid, rep(FALSE, (-length(valid)) %% 8L))
  reverse_each_byte <- as.vector(matrix(padded, nrow = 8L)[8:1, , drop = FALSE])
  reverse_each_byte[seq_along(valid)]
}

# 93e1.3  Recalculate typed modification from the older per-mille tracks
# A typed call contributes 5mCG or 5hmCG. The count-derived total in 45a
# can include additional untyped calls. Keep the exact per-mille arithmetic
# at the five-point cutoff. Each dyad receives the same weight.
measure_windows <- function(chr) {
  site <- read_sites(chr)
  words <- read_words(chr)
  grid <- check_grid(chr, site, words$pos)
  stopifnot(identical(dimnames(site$milli)[[2]], pools$sample_id))
  raw <- read_500(chr)
  starts <- words$pos %/% 500L * 500L
  runs <- rle(starts)
  stopifnot(identical(runs$values, raw$start), all(runs$lengths == raw$n))
  eligible <- raw$clean & raw$n >= minimum
  members <- which(rep(eligible, raw$n))
  windows <- raw[eligible, c("chrom", "start", "n", "wide")]
  by_window <- rep(seq_len(nrow(windows)), windows$n)
  stopifnot(all(windows$start[by_window] == starts[members]))
  good <- readRDS(file.path("53_sequence/agreement", paste0(chr, ".rds")))
  stopifnot(length(good) == length(words$pos), !anyNA(good),
            all(words$codes[members] >= 0L), all(words$shifted[members] >= 0L))
  reversed <- bit_order_test(good)
  windows$exact_big <- tabulate(by_window[good[members]], nbins = nrow(windows))
  windows$exact_little <- tabulate(by_window[reversed[members]], nbins = nrow(windows))
  ids <- grid$rows[members]
  m <- site$milli[ids, , "mc"]
  h <- site$milli[ids, , "hmc"]
  stopifnot(!anyNA(m), !anyNA(h))
  track <- rowsum((m + h) / 10, by_window, reorder = FALSE) / windows$n
  totals <- as.matrix(raw[eligible, paste0("total", 0:15)])
  typed <- as.matrix(raw[eligible, paste0("mc", 0:15)]) + as.matrix(raw[eligible, paste0("hmc", 0:15)])
  tail <- gain_loss[gain_loss$chrom == chr, ]
  use <- match(tail$start, windows$start)
  stopifnot(!anyNA(use), all(tail$n == windows$n[use]))
  counts <- list()
  differences <- list()
  for (k in seq_along(screens)) {
    screen <- screens[k]
    selected <- age_roles(age_folds$early[k], age_folds$late[k], pools)$screen
    age_difference <- function(values) {
      (values[, selected[3]] + values[, selected[4]]) / 2 -
        (values[, selected[1]] + values[, selected[2]]) / 2
    }
    track_change <- age_difference(track)
    total_change <- age_difference(totals)
    typed_change <- age_difference(typed)

    # The audit kept the gain and loss labels from the study. It rebuilt
    # stability with the older tracks, trying both clearance masks. Cross
    # the definition of modification and the mask to locate each change.
    gain <- loss <- rep(FALSE, nrow(windows))
    gain[use] <- tail[[paste0("gain", screen)]]
    loss[use] <- tail[[paste0("loss", screen)]]
    flags <- data.frame(gain, loss, all_clean = TRUE,
      stable_clean = abs(track_change) <= stable_limit,
      stable_wide = windows$wide & abs(track_change) <= stable_limit,
      stable_T_clean = abs(total_change) <= stable_limit,
      stable_T_wide = windows$wide & abs(total_change) <= stable_limit,
      stable_typed_wide = windows$wide & abs(typed_change) <= stable_limit)
    stopifnot(!anyNA(flags), all(!gain | windows$wide), all(!loss | windows$wide))
    windows[[paste0("track", screen)]] <- track_change
    windows[[paste0("T", screen)]] <- total_change
    windows[[paste0("typed", screen)]] <- typed_change
    for (group in names(flags)) {
      keep <- flags[[group]]
      windows[[paste0(group, screen)]] <- keep
      counts[[paste(screen, group)]] <- data.frame(chrom = chr, screen, group,
        windows = sum(keep), grid = sum(windows$n[keep]), exact_big = sum(windows$exact_big[keep]),
        exact_little = sum(windows$exact_little[keep]))
    }
    changed <- with(flags, stable_clean != stable_T_wide | stable_wide != stable_T_wide |
                         stable_typed_wide != stable_T_wide)
    differences[[screen]] <- data.frame(windows[changed, c("chrom", "start", "n", "wide")], screen,
      track_change = track_change[changed], typed_change = typed_change[changed],
      total_change = total_change[changed], flags[changed, ])
  }
  saveRDS(windows, file.path(out, "windows", paste0(chr, ".rds")))
  cat(chr, nrow(windows), "eligible windows,", nrow(grid$mismatch), "grid differences\n")
  list(support = grid$summary, sites = grid$mismatch, counts = bind_rows(counts),
       differences = bind_rows(differences))
}

# 93e1.4  Inspect chromosome 1 before combining the autosomes
first <- measure_windows("chr1")
print(first$support)
print(first$sites)
print(head(first$differences))
all_windows <- c(list(first), lapply(chromosomes[-1], measure_windows))
sizes <- bind_rows(lapply(all_windows, "[[", "support"))
extras <- bind_rows(lapply(all_windows, "[[", "sites"))
counts <- bind_rows(lapply(all_windows, "[[", "counts"))
changes <- bind_rows(lapply(all_windows, "[[", "differences"))
overall <- counts %>% group_by(screen, group) %>%
  summarise(across(c(windows, grid, exact_big, exact_little), sum), .groups = "drop")
switches <- changes %>% group_by(screen) %>%
  summarise(removed_by_clearance = sum(stable_clean & !stable_wide),
            lost_using_total = sum(stable_wide & !stable_T_wide),
            added_using_total = sum(!stable_wide & stable_T_wide),
            changed_at_typed_precision = sum(stable_wide != stable_typed_wide), .groups = "drop")
print(colSums(sizes[-1]))
print(filter(overall, screen == "11"))
print(switches)
write_precise(sizes, file.path(out, "grids.tsv"))
write_precise(extras, file.path(out, "grid_exceptions.tsv"))
write_precise(counts, file.path(out, "support.tsv"))
write_precise(overall, file.path(out, "eligibility.tsv"))
write_precise(changes, file.path(out, "changed_windows.tsv.gz"))
write_precise(switches, file.path(out, "stability_changes.tsv"))
cat("Saved the grid and all four control assignments in", out, "\n")
