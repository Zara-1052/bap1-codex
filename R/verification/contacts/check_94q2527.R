# Rscript verification/contacts/check_94q2527.R
# Rebuild the newly identified route from the frozen per-date tables.
# The alternative calculation starts at the individual shares and track
# totals, so exact date alignment is critical. Arithmetic tolerance 1e-12.
source("verification/contacts/compare.R")
source("94_claims/archive.R")
root <- "94_claims/tables"
numbers <- function(file) fread(file.path(root, "numbers", file))
final <- function(file) fread(file.path(root, "final", file))
audit <- "../reviews/opus_audit"
archived <- function(file) as.data.table(archive_table("9f8c747", file))
checks <- list()
dates <- archived("investigations/ub_composition/results/date_effects.tsv")[mark == "H2AK119ubLate"]
offsets <- archived("reviews/opus_redteam/results/claim1_gate_offsets.tsv")[statistic == "log2 total (lab offset)"]
early <- dates[, .(date, mean_log = as.numeric(offsets[, dates$date, with = FALSE]), up_depth = ov_up, down_depth = ov_down)]
early[, `:=`(up_scaled = up_depth + mean_log, down_scaled = down_depth + mean_log)]
fitted <- numbers("peak_dates.tsv")
fitted[, date := as.character(date)]
checks$added <- check_columns(fitted[definition == "as_read"], early, "frozen units plus mean-log offset",
                               "date", tolerance = 1e-12)
print(early)
stopifnot(round(mean(early$up_scaled), 2) == .44, round(mean(early$down_scaled), 2) == -.79)
for (side in c("readable", "workbook")) {
  location <- if (side == "workbook") "23_peak_coordinates/tables/24_normalization/exact" else "24_normalization/tables/exact"
  model <- fread(file.path(location, "class_effects_by_unit.tsv"))[
    system == "adult" & mark == "H2AK119ub" & method == "M2a_lab_tracks" & cls %in% c("ov_up", "ov_down")]
  wide <- dcast(model, unit ~ cls, value.var = "effect")
  checks[[side]] <- check_columns(fitted[definition == side],
      wide[, .(date = as.character(unit), up_scaled = ov_up, down_scaled = ov_down)],
      paste(side, "M2a"), "date", tolerance = 1e-12)
}
fix <- file.path(audit, "fix_rerun/results")
dev <- final("development_controls.tsv")
reference <- fread(file.path(fix, "heldout_summary_compare.tsv"))[quantity %in% dev$quantity & group %in% dev$group]
for (field in c("mean_old", "mean_new", "mean_change")) set(dev, j = field, value = round(dev[[field]], 6))
checks$development <- check_columns(dev, reference, "development controls", c("group", "quantity"),
                                    names(dev), tolerance = 1e-12)
matched <- final("matched_domains.tsv")
m <- fread(file.path(fix, "compartment_matched_compare.tsv"))[
    focal == "me3_only" & pc == "all" & mark == "me3" & age == "P12"]
checks$me3 <- check_columns(matched[mark == "me3"],
    data.table(version = c("halfpair", "fullpair"), mean = c(m$mean_old, m$mean_new),
      n_units = c(m$n_units_old, m$n_units_new), n_neg = c(m$n_neg_old, m$n_neg_new)),
   "P12 fragment versions", "version", tolerance = 5e-7, exact = c("n_units","n_neg"))
ring <- fread(file.path(fix, "ring1b_matched_all4_vs_260810.tsv"))[focal == "me3_only" & pc == "all"]
checks$ring <- check_columns(matched[mark == "ring1b"], ring, "RING1B cohorts", c("pairs", "version"),
  fields = c("mean","n_units","n_neg"), tolerance = 5e-7, exact = c("n_units","n_neg"))
ctrl <- fread(file.path(audit, "leave_ctrl3_out/leave_ctrl3_out.tsv"))
est <- final("exclusion_sizes.tsv")
stopifnot(max(abs(ctrl$difference)) == round(est$max_Ctrl3, 4))
cre <- fread(file.path(audit, "upstream/results/cre_date_effects_H2AK119ubLate.tsv"))[date == "mean_over_dates"]
cre_long <- melt(cre, id.vars = c("version", "date"), variable.name = "class", variable.factor = FALSE)
checks$mask <- check_columns(final("Cre_membership.tsv"), dcast(cre_long, class ~ version),
                             "mask exclusions", "class", tolerance = 1e-12)
uncertainty <- fread(file.path(audit, "code_delegates_2/verify/results/v1_intervals.tsv"))[
  model %in% c("date-level t", "library OLS") &
  ((startsWith(source, "primary ") & subset == "all 12") |
   (quantity == "H3K27me3 adult domain share" & subset == "all 8"))]
setnames(uncertainty, "fraction_of_ESC_at_lower_bound", "fraction_printed")
measured <- final("interval_scope.tsv")
for (f in c("est", "lo", "hi", "fraction_printed")) {
  valid <- which(!is.na(measured[[f]]))
  set(measured, i = valid, j = f, value = as.numeric(sprintf("%.5g", measured[[f]][valid])))
}
checks$intervals <- check_columns(measured, uncertainty, "intervals at export precision", c("quantity", "model"),
                                   fields = c("df", "est", "lo", "hi", "fraction_printed"))
pc <- file.path(audit, "rederive_me3_compartment")
source_grid <- fread(file.path(pc, "results/b_matched_contrasts_all_specs.tsv"))[
  assay == "ub_adult" & side %in% c("B", "B_sign"),
  .(mean = mean(value)), by = .(qmode, dmode, split, weights, estimator, side)]
checks$grid <- check_columns(final("B_comparisons.tsv")[check == "initial"], source_grid, "B and B sign",
  c("qmode","dmode","split","weights","estimator","side"), tolerance = 1e-12)
reviewer <- rbindlist(lapply(c("b_means.tsv", "f2_qsign_means.tsv"), function(f)
  fread(file.path(pc, "verify/results", f))[assay == "ub_adult" & side %in% c("B", "B_sign")]),
  fill = TRUE)
followup <- final("B_comparisons.tsv")[check == "followup"]
followup[, mean := round(mean, 6)]
checks$pc_terms <- check_columns(followup, reviewer,
    "five verifier estimates", c("quintiles","weights","side"), fields = "mean", tolerance = 1e-12)
grid <- fread(file.path(audit, "offset_marks/results/signatures.tsv"))[layer == "plotted"]
grid[, on_grid := frac_on_0p01_grid > .99]
checks$tracks <- check_columns(final("track_grid.tsv"), grid, "0.01 grid decisions", c("track", "set_id"),
   fields = c("frac_on_0p01_grid", "on_grid"), tolerance = 1e-12)
offset <- final("six_offsets.tsv")
o <- fread(file.path(audit, "offset_marks/offsets.tsv"))[layer == "plotted"]
selected <- merge(o, offset[, .(set_id, scheme)], by = c("set_id", "scheme"))
checks$offset <- check_columns(offset, selected[, .(set_id, scheme, estimate = log2_offset)], "quoted offsets",
                               c("set_id", "scheme"), tolerance = 1e-12)
reference <- file.path(audit, "norm_compare/results")
classes <- fread(file.path(reference, "class_effects_summary.tsv"))[system == "adult" & mark == "H2AK119ub"]
checks$classes <- check_columns(final("scale_variants.tsv")[release == "audit"], classes, "22 normalizations",
                                "method", tolerance = 1e-12)
benchmark <- fread(file.path(reference, "esc_benchmark.tsv"))[
    mark == "H2AK119ub" & method == "M2b_lab_rule_fragments"]
checks$esc <- check_columns(final("percent_recovered.tsv")[release == "audit"], benchmark, "calibration fraction",
                             "unit", tolerance = 1e-12)
bounds <- fread(file.path(reference, "peak_calls_H2AK119ub.tsv"))[, .(fewest = min(down), most = max(down)), by = design]
checks$down <- check_columns(final("call_ranges.tsv")[release == "audit"], bounds, "down calls", "design")
write_comparisons(checks, "94q2527.tsv")
