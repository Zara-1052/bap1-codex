# 66_noncg/section_66f3_window_rates.R
# Does non-CG protection increase inside a peak or in its flanks?
# Unit  an interval group, window, sequence context and pilot animal
# Inputs  66e2 chromosome windows, 66e3 core and 66f2 comparison groups
# Outputs  66_noncg/tables/pilot_group_{rates,deltas}.tsv.gz and pilot_left_edge.tsv
# Working directory  research/R. Rscript 66_noncg/section_66f3_window_rates.R

suppressPackageStartupMessages(library(data.table))
source("66_noncg/pilot_measurements.R")
source("shared/precision.R")
setDTthreads(1L)
out <- "66_noncg/tables"
regions <- readRDS(file.path(out, "pilot_regions.rds"))
groups <- readRDS(file.path(out, "pilot_groups.rds"))
basic <- c("CA","CAC","CAother","CY")
flank_gene <- c("long_CA_d_raw","long_clean_CA_d_raw","eligible_CA_d_raw")
full <- c("all","long_CA_d_raw","eligible_CA_d_raw")

# 66f3.1  Keep the number of intervals separate from the number of sites
# Each library's percentage is 100 times its sum of site fractions divided
# by its count of observations. Overlapping intervals can repeat a site.
group_rates <- function(x, group, zone) {
    rows <- group$indices[[1]] + 1L
    tn <- colSums(x$n[rows, , , drop = FALSE], dims = 1L)
    tm <- colSums(x$m[rows, , , drop = FALSE], dims = 1L)
    choices <- if (zone == "core" && group$subset %in% full) names(subsets) else basic
    rbindlist(lapply(choices, function(label) {
        columns <- subsets[[label]]
        sites <- rowSums(tn[, columns, drop = FALSE])
        amount <- rowSums(tm[, columns, drop = FALSE])
        data.table(feature = group$feature, subset = group$subset, group = group$group, zone,
                  context = label, n_interval = length(rows), sample = pilot_tracks,
                  n_site = sites, sum_frac = amount, pct = protected_percent(sites, amount))
    }))
}
measure_groups <- function(x, selected, zone) {
    rbindlist(lapply(seq_len(nrow(selected)), function(i) group_rates(x, selected[i], zone)))
}
core <- read_pilot_core()
example <- groups[feature == "K119ub" & subset == "all" & group == "up"]
print(group_rates(core, example, "core")[context == "CAC"])
measured <- list(core = measure_groups(core, groups, "core"))

# 66f3.2  Preserve the one-base BED sensitivity for adult H2AK119ub --------
# Only this comparison adds the closed left endpoint to the original
# interval. The two original physical flanks remain unchanged.
extra <- pilot_zone(regions, "left1bp")
for (field in c("n","m")) core[[field]] <- core[[field]] + extra[[field]]
measured$core_left1 <- measure_groups(core, groups[feature == "K119ub"], "core_left1")
rm(core, extra)
invisible(gc(FALSE))

# 66f3.3  Repeat at increasing distances, a fixed center and a summit ------
# The summit is unavailable for several peak families. Exclude those
# comparisons explicitly instead of adding zero-valued observations.
for (zone in setdiff(pilot_zones, "core")) {
    take <- groups[feature != "gene" | subset %in% flank_gene]
    if (zone == "summit1") take <- take[!feature %in% c("K119ub_P12","gene","GSTbroad","GST401")]
    x <- pilot_zone(regions, zone)
    measured[[zone]] <- measure_groups(x, take, zone)
    cat(zone, nrow(take), "group definitions\n")
    rm(x)
    invisible(gc(FALSE))
}
rates <- rbindlist(measured)
stopifnot(!anyDuplicated(rates, by = c("feature","subset","group","zone","context","sample")))
print(rates[, .(records = .N, no_data = sum(n_site == 0L)), by = zone])
write_precise(rates, file.path(out,"pilot_group_rates.tsv.gz"))

# 66f3.4  Average two libraries per genotype, separately by chemistry ------
# An interval group with no observations in any one library has an
# undefined contrast for that chemistry. Keep those missing values.
deltas <- dcast(rates, feature + subset + group + zone + context + n_interval ~ sample, value.var = "pct")
setcolorder(deltas, c("feature","subset","group","zone","context","n_interval",pilot_tracks))
effects <- pilot_effect(as.matrix(deltas[, ..pilot_tracks]))
deltas[, `:=`(emseq_delta = effects[, "emseq"], wgbs_delta = effects[, "wgbs"])]
print(deltas[feature == "K119ub" & subset == "all" & context == "CAC" & zone %in% c("core","adjacent1")])
write_precise(deltas, file.path(out,"pilot_group_deltas.tsv.gz"))
keys <- c("feature","subset","group","context")
edge <- merge(deltas[feature == "K119ub" & zone == "core" & context %in% basic],
              deltas[zone == "core_left1"], by = keys, suffixes = c("", "_left"), all = TRUE)
stopifnot(!anyNA(edge$n_interval), all(edge$n_interval == edge$n_interval_left))
edge[, `:=`(emseq_change_pp = emseq_delta_left - emseq_delta, wgbs_change_pp = wgbs_delta_left - wgbs_delta)]
write_precise(edge, file.path(out,"pilot_left_edge.tsv"))
cat("Saved all group measurements, paired changes and left-edge sensitivity in", out, "\n")
