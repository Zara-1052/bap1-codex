# Rscript verification/contacts/check_94q2122.R
# Exact figure identities, groups, marker counts and unchanged rows.
# Allow 1e-12 for means of identical pair-level records. The separate
# fix_rerun output used six decimals and verifier controls four.
source("verification/contacts/compare.R")
source("94_claims/archive.R")
root <- "../investigations/ub_composition"
audit <- "../reviews/opus_audit"
source_figures <- file.path(root, "figures")
result <- file.path(root, "results")
fresh <- function(file) fread(file.path("94_claims/tables/figures", file))
v <- "verification/contacts"
checks <- list()
reference <- fread(file.path(result, "figure_polycomb_data.tsv"))
old <- fread(file.path(result, "superseded/figure_polycomb_data.tsv.preaudit"))
normal <- function(d) d[!startsWith(panel, "C ") & !startsWith(panel, "Sensitivity")]
checks$unchanged <- check_columns(normal(reference), normal(old), "24 unchanged rows")
earlier <- fresh("polycomb_panels.tsv")
for (name in c("historical", "three_pairs")) {
  recorded <- if (name == "historical") copy(old) else copy(reference)
  recorded[, included := !startsWith(panel, "Sensitivity")]
  recorded[, panel := ifelse(included, substr(panel, 1L, 1L), "C")]
  x <- earlier[release == name]
  x[, panel := substr(panel, 1, 1)]
  checks[[name]] <- check_columns(x, recorded, paste(name, "all panel values"),
    c("panel", "class", "included"), tolerance = 1e-12, exact = "n_units")
}
original <- old[startsWith(panel, "C "), .(class, previous_mean = mean)]
checks$restore <- check_columns(fresh("RING1B_four_pairs.tsv"), original, "restored fourth pair",
                               "class", tolerance = 1e-12)
ring <- reference[startsWith(panel, "C ") | startsWith(panel, "Sensitivity")]
ring[, included := startsWith(panel, "C ")]
checks$direct <- check_columns(fresh("RING1B_summary.tsv"), ring, "direct RING1B", c("class", "included"),
                 fields = c("mean", "min", "max", "n_units"), tolerance = 1e-12, exact = "n_units")
rerun <- fread(file.path(audit, "fix_rerun/results/ring1b_other_assays_all4_vs_260810.tsv"))
points <- fresh("RING1B_points.tsv")
for (label in c("all4", "260810_only")) {
  sample <- if (label == "all4") points else points[included == TRUE]
  stats <- sample[, .(mean = mean(log_ratio), min = min(log_ratio), max = max(log_ratio),
                       n_units = .N, n_neg = sum(log_ratio < 0)), by = .(quantity = group)]
  stats[quantity == "hox", quantity := "hox_raw"]
  selected <- rerun[pairs == label & quantity %in% stats$quantity]
  checks[[label]] <- check_columns(stats, selected, paste("fix_rerun", label), "quantity",
    fields = c("mean", "min", "max", "n_units", "n_neg"), tolerance = 5e-7 + 1e-15,
    exact = c("n_units", "n_neg"))
}

# The plotted density point is a mean over one subset. Its horizontal
# range uses all supported deciles across both choices of area and filter.
table <- fread(file.path(audit, "code_delegates_1/verify/results/v7_density_unit_summary.tsv"))
valid <- table[quiet_subset %in% c("strict5","heldout_mutpeaks") & n_splits == 6 & decile %in% 4:7]
expected <- valid[, .(low = min(diff_mean), high = max(diff_mean),
      point = mean(diff_mean[unit == "per_nonN_base" & quiet_subset == "heldout_mutpeaks" & decile <= 6]))]
density <- fread("94_claims/tables/numbers/density_range.tsv")
checks$density <- check_columns(density[version == "workbook"], expected, "revised density range and point",
                                  tolerance = 1e-12)
# Compare the recovered three-control and pooled-share estimates with the
# independently retained per-library table, using its four printed digits.
p <- fread(file.path(audit, "code_delegates_2/verify/results/v2_ring1b_pooled.tsv"))
pooled <- fresh("pooled_controls.tsv")
comparison <- p[reference == "pooled_mean_shares", .(library, pooled = adj_hox,
  pooled_up = adj_ov_up, pooled_down = adj_ov_down)]
checks$pool <- check_columns(pooled, comparison, "pooled controls", "library", tolerance = 5e-5)
means <- p[reference != "pooled_mean_shares", .(library, adj_hox, adj_ov_down, adj_ov_up)][,
  .(n = .N, mean_contrast = mean(adj_hox), mean_down = mean(adj_ov_down), mean_up = mean(adj_ov_up)), by = library]
checks$mean <- check_columns(pooled, means, "mean of control comparisons", "library", tolerance = 5e-5, exact = "n")
ranges <- fresh("control_range.tsv")
stopifnot(!any(ranges$three_inside), all(ranges$four_inside), all(ranges$negative_up == 1L),
          all(round(ranges$hox_max_abs, 4) == .3699))
paired <- fresh("historical_pair_groups.tsv")
checks$groups <- check_columns(paired[measurement %in% c("matched domain halfpair", "raw Hox"),
                                     .(measurement, pair_set, value = round(mean, 2))],
  data.table(measurement = rep(c("matched domain halfpair", "raw Hox"), each = 2),
    pair_set = rep(c("p1_p2", "p3_p4"), 2), value = c(-.08,-.77,-.38,-.93)),
    "reported two-pair summaries", c("measurement", "pair_set"))
stopifnot(round(fresh("quiet_correlations.tsv")$hox_r, 2) == .86)

# Validate both final render copies, every pre-audit figure and each
# previously decoded page. Open both pairs visually as described in 94.md.
hash <- function(path) unname(tools::md5sum(path))
receipts <- list()
for (file in c("ub_composition_main", "polycomb_classes")) {
  for (type in c("pdf", "png")) {
    target <- paste0(file, ".", type)
    for (age in c("before", "after")) {
      version <- if (age == "before") "f00e3b7" else "0de7162"
      candidate <- if (age == "before") file.path(source_figures, "superseded", paste0(target, ".preaudit")) else
          file.path(source_figures, target)
      git_file <- archive_copy(version, file.path("investigations/ub_composition/figures", target))
      check <- data.frame(file = target, age, reference = hash(git_file), recorded = hash(candidate))
      if (type == "pdf") {
        filename <- paste0(file, if (age == "before") ".preaudit" else "", ".pdf.txt")
        extracted <- tempfile()
        status <- system2("pdftotext", c("-layout", shQuote(candidate), shQuote(extracted)))
        stopifnot(status == 0)
        check$historical_text <- hash(file.path(audit, "docfix/verify/results", filename))
        check$text <- hash(extracted)
      }
      receipts[[length(receipts) + 1L]] <- check
    }
  }
}
digests <- rbindlist(receipts, fill = TRUE)
write_precise(digests, file.path(v, "94q21_renders.tsv"))
stopifnot(all(digests$reference == digests$recorded), all(digests[!is.na(text), historical_text == text]),
          length(unique(digests$reference)) == 8L)
panelD <- file.path(result, "figure_panelD.tsv")
stopifnot(hash(panelD) == hash(file.path(result, "superseded/figure_panelD.tsv.preaudit")))
write_comparisons(checks, "94q2122.tsv")
