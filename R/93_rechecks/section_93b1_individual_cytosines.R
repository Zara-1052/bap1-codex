# 93_rechecks/section_93b1_individual_cytosines.R
# Does each summit window or within-gene block include the intended cytosines?
# Unit    One plus-strand C on the mm10 autosomes, observed in sixteen pools
# Inputs  01b,c positions and counts, 45a pool identities, 29m1 summits, 29c08 pieces
# Outputs 93_rechecks/tables/sites/ with assignments and percentages by region and pool
# From research/R on EC2 run   Rscript 93_rechecks/section_93b1_individual_cytosines.R

suppressPackageStartupMessages(library(dplyr))
source("shared/measurements.R")
source("shared/precision.R")
summits <- read.delim("29_polycomb/tables/methyl/connected/methyl_keys_main.tsv")
pieces <- read.delim("29_coding/tables/me1_blocks_parts.tsv.gz")
pools <- read.delim("45_acquisition/tables/libraries.tsv") %>% arrange(offset)
spot <- c("chr18", "chr19")
out <- "93_rechecks/tables/sites"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
stopifnot(!anyDuplicated(summits$landmark), identical(pools$offset, 0:15),
          !anyDuplicated(pools$sample_id), all(summits$start == summits$center - 2000),
          all(summits$end == summits$center + 2001))
print(pools)

# 93b1.1  Count only CpGs classified in every pool
# A missing 5hmCG call at a measured CpG contributes zero. A pool with
# no cytosine classification excludes the site from all sixteen means.
read_observed_dyads <- function(chr) {
  sites <- read_sites(chr)
  early <- read_counts("P12", chr)
  adult <- read_counts("adult", chr)
  count <- function(field) {
    values <- cbind(early[, , field], adult[, , field])
    stopifnot(!anyDuplicated(colnames(values)), setequal(colnames(values), pools$sample_id))
    values[, pools$sample_id]
  }
  total <- count("num_modC")
  depth <- total + count("num_C")
  eligible <- rowSums(depth > 0L) == 16L
  stopifnot(nrow(total) == length(sites$pos), all(diff(sites$pos) > 0L))
  # Keep total separate. Some modified calls were not typed as M or H.
  forms <- list(T = total[eligible, ], M = count("num_mC")[eligible, ],
                H = count("num_hmC")[eligible, ])
  stopifnot(all(forms$M + forms$H <= forms$T), all(total <= depth))
  list(position = sites$pos[eligible], depth = depth[eligible, ], forms = forms,
       excluded = sum(!eligible), counts_only = sum(eligible & !sites$common),
       track_only = sum(!eligible & sites$common))
}

# 93b1.2  Index the plus C in each half-open interval
# A summit contributes one interval. A gene block may have several retained
# pieces. The union counts each site once within that block, and different
# summit windows can legitimately share a site.
sites_in_pieces <- function(position, regions, group, shift = 0L) {
  boundary <- site_bounds(position + shift, regions$start, regions$end)
  piece <- rep(seq_len(nrow(regions)), boundary$n)
  idx <- rep(boundary$left, boundary$n) + sequence(boundary$n)
  stopifnot(all(position[idx] + shift >= regions$start[piece]),
            all(position[idx] + shift < regions$end[piece]))
  rows <- data.frame(group = group[piece], index = idx, position = position[idx])
  rows <- rows[order(rows$group, rows$index), ]
  rows[!duplicated(rows[c("group", "index")]), ]
}

# The earlier two-chromosome check averaged individual sites directly.
# Keep that sum order for each group and pool. A zero-site group has no mean.
direct_measurements <- function(dyads, membership, n_groups) {
  n <- tabulate(membership$group, nbins = n_groups)
  answer <- data.frame(n = n)
  ii <- membership$index
  for (form in names(dyads$forms)) {
    values <- 100 * dyads$forms[[form]][ii, , drop = FALSE] / dyads$depth[ii, , drop = FALSE]
    total <- rowsum(values, membership$group)
    region <- matrix(NA_real_, n_groups, ncol(values))
    region[n > 0, ] <- total / n[n > 0]
    answer[paste0(form, pools$offset)] <- region
  }
  answer
}

# The follow-up measured all windows by subtracting chromosome-wide sums.
# A recursion s[i] = x[i] + s[i-1] stores each sum at double precision.
# Subtraction of large nearly equal totals can affect the final digits.
cumulative_measurements <- function(dyads, windows) {
  bounds <- site_bounds(dyads$position, windows$start, windows$end)
  answer <- data.frame(n = bounds$n)
  for (form in names(dyads$forms)) for (j in seq_len(nrow(pools))) {
    fraction <- 100 * dyads$forms[[form]][, j] / dyads$depth[, j]
    running <- c(0, as.numeric(stats::filter(fraction, filter = 1, method = "recursive")))
    observed <- running[bounds$right + 1L] - running[bounds$left + 1L]
    answer[[paste0(form, pools$offset[j])]] <- ifelse(bounds$n > 0, observed / bounds$n, NA_real_)
  }
  answer
}

# 93b1.3  Inspect the first landmark and its input counts
# To try another landmark, replace the first ID below and inspect the
# position, classified depth and the 5hmCG fraction of an adult control.
example <- summits[1, ]
first <- read_observed_dyads(example$chrom)
members <- sites_in_pieces(first$position, example, 1L)
adult <- which(pools$stage == "adult" & pools$condition == "control")[1]
example_sites <- data.frame(landmark = example$landmark, position = members$position,
                            library = pools$sample_id[adult],
                            H = first$forms$H[members$index, adult],
                            depth = first$depth[members$index, adult]) %>%
  mutate(percent_H = 100 * H / depth)
print(head(example_sites))
cat("Mean 5hmCG at", example$landmark, "is", mean(example_sites$percent_H), "%\n")
write_precise(example_sites, file.path(out, "first_window.tsv"))

# 93b1.4  Repeat across the 19 autosomes, retaining every assignment
windows_direct <- windows_prefix <- membership <- support <- list()
shifted <- shifted_members <- block_means <- block_members <- list()
for (chr in paste0("chr", 1:19)) {
  dna <- if (chr == example$chrom) first else read_observed_dyads(chr)
  windows <- filter(summits, chrom == chr) %>% select(landmark, chrom, start, end)
  index <- seq_len(nrow(windows))
  hits <- sites_in_pieces(dna$position, windows, index)
  membership[[chr]] <- data.frame(landmark = windows$landmark[hits$group], chrom = chr,
                                  position = hits$position)
  windows_direct[[chr]] <- cbind(windows, direct_measurements(dna, hits, nrow(windows)))
  windows_prefix[[chr]] <- cbind(windows, cumulative_measurements(dna, windows))
  stopifnot(all(windows_direct[[chr]]$n == windows_prefix[[chr]]$n))
  support[[chr]] <- data.frame(chrom = chr, landmarks = nrow(windows), common = length(dna$position),
                              excluded = dna$excluded, counts_only = dna$counts_only,
                              track_only = dna$track_only)
  cat(chr, nrow(windows), "landmarks,", length(dna$position), "eligible sites\n")
  if (chr %in% spot) {
    # Is a one-base conversion needed for the integer-count array?
    # Preserve true positions, and shift only the membership test.
    moved <- sites_in_pieces(dna$position, windows, index, shift = -1L)
    shifted[[chr]] <- cbind(windows, direct_measurements(dna, moved, nrow(windows)))
    shifted_members[[chr]] <- data.frame(landmark = windows$landmark[moved$group],
                                         chrom = chr, position = moved$position)
    # Use the joint key because an ordinal within a gene has a different meaning.
    parts <- filter(pieces, chrom == chr)
    blocks <- distinct(parts, id, block, chrom) %>% arrange(id, block) %>%
      mutate(group = row_number())
    parts <- left_join(parts, blocks, by = c("id", "block", "chrom"), relationship = "many-to-one")
    inside <- sites_in_pieces(dna$position, parts, parts$group)
    block_members[[chr]] <- cbind(blocks[inside$group, c("id", "block", "chrom")],
                                   position = inside$position)
    block_means[[chr]] <- cbind(blocks[c("id", "block", "chrom")],
                                 direct_measurements(dna, inside, nrow(blocks)))
  }
}

# 93b1.5  Report exactly which CpGs would change membership
ordinary <- filter(bind_rows(membership), chrom %in% spot)
translated <- bind_rows(shifted_members)
site_changes <- bind_rows(
  removed = anti_join(ordinary, translated, by = c("landmark", "chrom", "position")),
  added = anti_join(translated, ordinary, by = c("landmark", "chrom", "position")),
  .id = "change_after_shift")
print(site_changes)
print(bind_rows(support))
write_precise(bind_rows(support), file.path(out, "support.tsv"))
write_precise(bind_rows(membership), file.path(out, "window_sites.tsv.gz"))
write_precise(site_changes, file.path(out, "shifted_changes.tsv"))
write_precise(bind_rows(block_members), file.path(out, "block_sites.tsv.gz"))
write_precise(bind_rows(block_means), file.path(out, "block_means.tsv.gz"))
write_precise(bind_rows(windows_direct), file.path(out, "window_means.tsv.gz"))
write_precise(bind_rows(windows_prefix), file.path(out, "window_cumulative.tsv.gz"))
write_precise(bind_rows(shifted), file.path(out, "window_shifted.tsv.gz"))
cat("Saved window, block and one-base checks in", out, "\n")
