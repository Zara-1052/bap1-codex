# Verify 27x2–3 against two original program results. The 14-file output
# is archived. The 13-file counterpart is a new isolated replay. Use
# the 27jl tolerances of 1e-9 absolute and 1e-10 relative for means and
# 1e-10 for weights. Multiply the absolute bound by 100 for percentages.
# Rscript verification/chromatin/check_27x2.R from research/R
source("verification/chromatin/compare_tables.R")
root <- "27_esc/tables/thirteen/impact"
study <- "../investigations/polycomb/results"
copy <- Sys.getenv("BAP1_ESC_13_REPLAY")
stopifnot(nzchar(copy))
early <- file.path(copy, "study/results")
specifications <- c("50_all", "50_distinct", "25_all", "100_all")
keys <- c("width", "mode", "selection", "model", "summary")
source_effect <- function(path, cohort) {
  table <- rbindlist(lapply(specifications, function(spec) {
    f <- file.path(path, paste0("conway_ev_", spec, "_effects.tsv.gz"))
    fread(f)[mark == "tri" & population == "all" & contrast == "EV"]
  }))
  keep <- c("n_site", "estimate", "chr_low", "chr_high")
  fields <- c(keys, keep)
  result <- table[, ..fields]
  setnames(result, keep, paste0(keep, "_", cohort))
  result
}
paired <- merge(source_effect(early, 13), source_effect(study, 14), by = keys)
paired[, difference := estimate_13 - estimate_14]
paired[, sign_change := sign(estimate_13) != sign(estimate_14)]
paired[, interval_change := (chr_low_13 > 0) != (chr_low_14 > 0) | (chr_high_13 < 0) != (chr_high_14 < 0)]
fields <- names(paired)
measure <- fread(file.path(root, "effects.tsv"))
numbers <- grep("^(estimate_|chr_|difference)", fields, value = TRUE)
compare_tables("27x_impact", measure[, ..fields], paired, keys, numbers, 1e-9, 1e-10,
               setNames(as.list(rep(0, length(numbers))), numbers))
print(measure[sign_change | interval_change, .(width, mode, model, selection, summary, sign_change, interval_change)])

# Check all event labels and count denominators, with special attention
# to the case where the newly available pair has no reads in a window.
sites <- fread(file.path(root, "site_changes.tsv.gz"))
stopifnot(!anyDuplicated(sites, by = c("scale", "row")))
site_calls <- function(path, scale) {
  meta <- fread(file.path(path, "conway_ev_scales.tsv"))[mark == "tri"]
  d <- fread(file.path(path, "conway_ev_50kb_counts.tsv.gz"))
  y <- as.matrix(d[, meta$gsm, with = FALSE])
  wt <- which(meta$cell == "vec_wt")
  ko <- which(meta$cell == "vec_ko")
  signal <- sweep(y + .5, 2L, meta[[paste0(scale, "_factor")]], "*")
  delta <- log2(signal[, ko, drop = FALSE] / signal[, wt, drop = FALSE])
  total <- y[, ko, drop = FALSE] + y[, wt, drop = FALSE]
  ok <- rowSums(total > 0) == length(wt)
  d[, .(row, chrom, start, end, state = fcase(!ok, "missing", rowMeans(delta) > 0, "gain",
             rowMeans(delta) < 0, "loss", default = "tie"),
         gain_all = ok & rowSums(delta > 0) == length(wt),
         loss_all = ok & rowSums(delta < 0) == length(wt),
         below_ten_reads = rowSums(total) < 10)]
}
for (kind in c("cpm", "rx")) {
  fields <- c("row", "chrom", "start", "end")
  comparison <- merge(site_calls(early, kind), site_calls(study, kind), by = fields, suffixes = c("_13", "_14"))
  compare_tables(paste0("27x_sites_", kind), sites[scale == kind, !"scale"], comparison, fields)
}
transitions <- fread(file.path(root, "transitions.tsv"))
stopifnot(nrow(sites) == sum(transitions$sites))
print(sites[, .(sites = .N, reversals = sum(state_13 != state_14 & state_14 != "missing"),
              extra_missing = sum(state_13 != "missing" & state_14 == "missing")), by = scale])

# Check estimates, labels, population and scale for every plotted point.
ratio <- fread(file.path(root, "pair_ratios.tsv"))
full <- fread(file.path(study, "conway_ev_50_all_effects.tsv.gz"))[
  mark == "tri" & summary == "ratio" & model == "local" & selection %in% c("active_upper","intergenic_upper"),
  .(selection, contrast, n_site, estimate, low = chr_low, high = chr_high)]
fields <- names(full)
compare_tables("27x_ratio_plot", ratio[, ..fields], full, c("selection", "contrast"),
               c("estimate", "low", "high"), 1e-9, 1e-10)
rates <- fread(file.path(root, "pair_gain_rates.tsv"))
frequency <- function(path, measure_id, name) {
  fread(file.path(path, "conway_ev_group_events.tsv"))[scale == "rx" & measure == measure_id,
       .(selection, label = name, estimate = 100 * diff, low = 100 * chr_low, high = 100 * chr_high)]
}
rates_old <- rbind(frequency(early, "gain", "Pair 1 positive"), frequency(study, "gain", "Mean positive"),
                   frequency(study, "gain_all", "Both positive"))
fields <- names(rates_old)
compare_tables("27x_rate_plot", rates[, ..fields], rates_old, c("selection", "label"),
               c("estimate", "low", "high"), 1e-7, 1e-10)
stopifnot(all(ratio$label == c("Pair 1","Pair 2","Mean of pairs")[match(ratio$contrast, c("EV_1","EV_2","EV"))]),
          all(rates$area == ifelse(rates$selection == "active_upper", "WT-active", "Intergenic")),
          all(ratio$area == ifelse(ratio$selection == "active_upper", "WT-active", "Intergenic")))
for (suffix in c("pdf","png")) {
  path <- paste0("27_esc/figures/esc_pair_coverage.", suffix)
  cat(path, digest::digest(file = path, algo = "sha256"), "\n")
}
