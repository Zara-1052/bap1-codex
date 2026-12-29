# 94_claims/section_94q07_laboratory_scale.R
# How much of a reported H2AK119ub loss depends on the plotting scale?
# Unit    A 50 bp track percentile or a mutant-minus-control within-date contrast
# Inputs  22e, 24a,b,f, 28 red-team exclusions, workbook-start alternatives from 23co04 and 92o
# Outputs 94_claims/tables/numbers/ with percentile targets, offsets and two routes to peak effects
# From research/R run   Rscript 94_claims/section_94q07_laboratory_scale.R

suppressPackageStartupMessages(library(dplyr))
source("94_claims/claim_values.R")
out <- "94_claims/tables/numbers"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
scale <- "24_scale/tables"
tracks <- read.delim(file.path(scale, "historical/p99_other_marks.tsv"))
revised_tracks <- read.delim(file.path(scale, "p99_other_marks.tsv"))
plotted <- read.delim(file.path(scale, "lab_scale_effects.tsv"))
gate <- read.delim("28_redteam/tables/claim1_gate_offsets.tsv", check.names = FALSE)
depth <- read.delim("22_ubiquitin/tables/historical/date_effects.tsv") %>% filter(mark == "H2AK119ubLate")
consistent <- read.delim("22_ubiquitin/tables/date_effects.tsv") %>% filter(mark == "H2AK119ubLate")
converted <- read.delim("92_provenance/tables/overlay/date_effects.tsv") %>% filter(mark == "H2AK119ubLate")
trace <- read.delim(file.path(scale, "trace/date_effects.tsv"))
workbook_trace <- read.delim("23_peak_coordinates/tables/24_scale/trace/date_effects.tsv")

# 94q07.1  Separately verify the common percentile and the total area
# Equal 99th percentiles do not imply equal signal summed over the genome.
# Track assignments and summation precision changed after the initial check.
summarize_tracks <- function(x) {
  x %>% group_by(mark) %>% summarise(libraries = n(), targets = n_distinct(p99_labbins),
        low = min(p99_labbins), high = max(p99_labbins), .groups = "drop")
}
targets <- bind_rows(earlier = summarize_tracks(tracks), revised = summarize_tracks(revised_tracks),
                     .id = "version")
print(targets)
write_precise(targets, file.path(out, "percentile_targets.tsv"))
claims <- list()
for (mark_name in c("H2AK119ub", "H3K27ac", "H3K27me3")) {
  expected <- c(H2AK119ub = 8.49, H3K27ac = 33.71, H3K27me3 = 25.08)[[mark_name]]
  x <- filter(targets, mark == mark_name)
  stopifnot(all(x$targets == 1L))
  claims[[mark_name]] <- claim_values(paste0("p99_", mark_name), "p99", expected,
    x$low[1], x$low[2], unit = "track", change = "correct assignment and accumulation")
}

# 94q07.2  Compare a log of mean totals with a mean of log totals
# Both methods average dates equally. Their difference can arise only on
# replicated dates. The original H2AK119ub calculation below used full
# track integrals, while a separate diagnostic used the older downcast file.
date_offsets <- function(d) {
  d %>% group_by(mark, date) %>%
    summarise(n_ctrl = sum(genotype == "ctrl"), n_mut = sum(genotype == "mut"),
      log_of_means = log2(mean(readable_total[genotype == "mut"]) /
                          mean(readable_total[genotype == "ctrl"])),
      mean_of_logs = mean(log2(readable_total[genotype == "mut"])) -
                     mean(log2(readable_total[genotype == "ctrl"])), .groups = "drop")
}
offsets <- bind_rows(earlier = date_offsets(tracks), revised = date_offsets(revised_tracks), .id = "version")
print(filter(offsets, mark == "H2AK119ub"))
write_precise(offsets, file.path(out, "offsets_by_date.tsv"))
summary <- offsets %>% group_by(version, mark) %>%
  summarise(estimate = mean(log_of_means), low = min(log_of_means), high = max(log_of_means),
            mean_log = mean(mean_of_logs), .groups = "drop")
print(summary)
write_precise(summary, file.path(out, "offset_summary.tsv"))
for (mark_name in c("H3K27ac", "H3K27me3")) {
  expected <- if (mark_name == "H3K27ac") c(.16, -.04, .35) else c(.24, .16, .37)
  x <- filter(summary, mark == mark_name)
  claims[[paste0("offset", mark_name)]] <- claim_values(paste0("offset_", mark_name),
    c("mean", "minimum", "maximum"), expected, as.numeric(x[1, 3:5]), as.numeric(x[2, 3:5]),
    change = "correct assignment and accumulation")
}
marks <- c("H3K27ac", "H3K27me3", "ATAC")
offset_means <- function(label) {
  x <- filter(summary, version == label)
  x$estimate[match(marks, x$mark)]
}
claims$other <- claim_values("offset_table_other", marks, c(.155, .236, .010),
    offset_means("earlier"), offset_means("revised"), 3, change = "correct assignment and accumulation")
area <- filter(plotted, class == "readable") %>% arrange(date)
times <- area$date
alternative <- filter(gate, statistic == "log2 total (lab offset)")
stated <- c(-.299, -.435, -.170, -.200)
claims$ub <- claim_values("ub_offset_mean", "mean", -.276, mean(area$lab_scale), digits = 3)
claims$ub_dates <- claim_values("ub_offset_dates_table", times, stated, area$lab_scale, digits = 3)
claims$ub_gate <- claim_values("ub_offset_dates_gate", times, stated, as.numeric(alternative[times]), digits = 3)

# 94q07.3  Remove the strongest control classes from the percentile calculation
# The fraction uses the original lab offset as its denominator. The two
# exclusion sets are nested, so the percentages cannot be added together.
keys <- c("lab_set_autosomes_excl_ctrl_active_flank_p99",
          "lab_set_autosomes_excl_ctrl_active_flank_ubother_p99")
restricted <- gate[match(keys, gate$statistic), ]
removed <- 100 * (1 - restricted$offset_mean / alternative$offset_mean)
print(data.frame(keys, restricted$offset_mean, removed))
claims$removal <- claim_values("offset_fraction_control_classes", c("active and flank", "also other ub"),
                               c(36, 58), removed, digits = 0, unit = "percent of offset")

# 94q07.4  Preserve the denominator used for the reported seven classes
stated_classes <- c(me3_only = -.165, quiet = -.164, active = .33, flank = .161, ub_other = .199,
                    quiet_inter = -.126, quiet_genic = -.210)
groups <- names(stated_classes)
levels <- data.frame(class = groups, depth_log2 = colMeans(depth[groups])) %>%
  left_join(plotted %>% group_by(class) %>% summarise(lab_log2 = mean(lab_scale)),
            by = "class", relationship = "one-to-one") %>%
  mutate(lab_to_depth = lab_log2 / depth_log2, sign_change = sign(depth_log2) != sign(lab_log2))
print(levels)
write_precise(levels, file.path(out, "class_scales.tsv"))
for (i in seq_along(groups)) {
  digits <- if (groups[i] %in% c("active", "quiet_genic")) 2 else 3
  claims[[groups[i]]] <- claim_values(paste0("depth_", groups[i]), groups[i],
        stated_classes[i], levels$depth_log2[i], digits = digits)
}
negative <- c("me3_only", "quiet", "quiet_inter", "quiet_genic")
ratio <- levels$lab_to_depth[match(negative, levels$class)]
# The reviewer accepted 2 through 3.25 as "two to three times". Preserve
# that rule but show the intergenic value above three without truncating it.
claims$ratio <- claim_values("lab_vs_depth_ratio", negative, rep(NA_real_, 4), ratio,
  unit = "ratio", wording = if (all(ratio >= 2 & ratio <= 3.25)) "MATCH" else "CHECK")
claims$active_dates <- claim_values("active_4of4", "positive dates", 4, sum(depth$active > 0),
                                    digits = 0, unit = "dates")

# 94q07.5  Separate track scaling, depth plus offset and overlay choice
# The two originally printed peak values need to come from one estimator.
# Compare them at full precision, including the effect of the restored bases.
track_average <- function(d) {
  values <- d %>% filter(scale == "lab_rnorm", date != "mean_over_dates")
  stopifnot(nrow(values) == 4L)
  c(up = mean(values$ub_up), down = mean(values$ub_down))
}
depth_average <- function(d) c(up = mean(d$ov_up), down = mean(d$ov_down))
reported_pair <- track_average(trace)
revised_pair <- track_average(workbook_trace)
diagnostics <- rbind(depth = depth_average(depth), readable_depth = depth_average(consistent),
    workbook_readable_depth = depth_average(converted), depth_plus_offset = depth_average(depth) + mean(area$lab_scale),
    track = reported_pair, workbook_track = revised_pair)
print(diagnostics)
write_precise(data.frame(method = rownames(diagnostics), diagnostics), file.path(out, "peak_estimators.tsv"))
claims$depth <- claim_values("diffbind_depth", c("up", "down"), c(.71, -.51),
  depth_average(depth), depth_average(converted), change = "readable overlay and workbook starts")
claims$track <- claim_values("diffbind_lab", c("up", "down"), c(.44, -.79), reported_pair, revised_pair,
  change = "workbook starts")
write_precise(bind_rows(claims), file.path(out, "laboratory.tsv"))
cat("Saved", length(claims), "comparisons and their date-level inputs in", out, "\n")
