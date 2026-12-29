# 94_claims/section_94q11_spatial_and_scale.R
# Which comparisons capture a regional trend or a shift attributable to the scale?
# Unit    Distance band, megabase, gene, date or assayed region as indicated
# Inputs  94q05 distances, 26 megabase and RNA fits, 67 red-team models, 28 spike, 24g scales
# Outputs 94_claims/tables/numbers/ with the two map definitions, controls, calibration and figures 1J/M
# From research/R run   Rscript 94_claims/section_94q11_spatial_and_scale.R

suppressPackageStartupMessages(library(dplyr))
source("94_claims/claim_values.R")
out <- "94_claims/tables/numbers"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
curves <- read.delim("94_claims/tables/distance/distance_effects.tsv")
fractions <- read.delim("94_claims/tables/distance/composition.tsv")
maps <- read.delim("26_background/tables/maps/regional_maps_correlations.tsv")
models <- read.delim("67_snp_blocks/redteam/claim3_background_model.tsv")
rna <- read.delim("26_background/tables/rna/clustered_slopes.tsv")
calibration <- read.delim("28_spike/tables/expansion/mark_summary.tsv")
batches <- read.delim("28_spike/tables/expansion/date_differences.tsv")
regions <- read.delim("24_scale/tables/regions/region_stats.tsv")
claims <- list()

# 94q11.1  Distinguish all plotted bins from quiet, intergenic ones
ends <- function(rule, label) {
  x <- filter(curves, start_rule == rule, set == label)
  x$mean[match(c("5-10kb", ">500kb"), x$distance)]
}
plot_old <- ends("as_read", "panelB_set")
quiet_old <- ends("as_read", "quiet_only")
plot_new <- ends("workbook", "panelB_set")
quiet_new <- ends("workbook", "quiet_only")
claims$quiet <- claim_values("quiet_distance", c("5-10kb", ">500kb"), c(.36, -.29), quiet_old,
                             quiet_new, change = "workbook starts")
mixed <- filter(fractions, band >= 5, measure == "control_fragments_6libs")
claims$plot <- claim_values("panelB_vs_text", c("plot near", "plot far", "quiet near", "quiet far"),
  rep(NA_real_, 4), c(plot_old, quiet_old), c(plot_new, quiet_new), digits = 3,
  change = "workbook starts", wording = if (any(mixed$frac_not_quiet > 0)) "MISMATCH" else "MATCH")

# 94q11.2  Compare correlation with explained variance
# Correlation of maps made on two dates measures reproducibility. The
# proportion explained by sequence and signal covariates depends on model.
repeat_map <- filter(maps, kind == "within_mark_between_dates", startsWith(a, "H2AK119ub"))
print(select(repeat_map, a, b, n_bins, pearson))
claims$map <- claim_values("map_r", c("minimum", "maximum"), c(.91, .96),
                          range(repeat_map$pearson), unit = "Pearson r")
variance <- models %>% group_by(features) %>%
  summarise(splits = n(), low = 100 * min(R2_a, R2_b), high = 100 * max(R2_a, R2_b),
            .groups = "drop")
print(variance)
k4 <- filter(variance, features == "+k4 background")
claims$variance <- claim_values("map_variance_k4", c("minimum", "maximum"), c(38, 50),
                               c(k4$low, k4$high), digits = 0, unit = "percent variance")
write_precise(variance, file.path(out, "variance_models.tsv"))

# 94q11.3  Remove genes near their own H2AK119ub gain
# Start from the same fully adjusted model and compare the intergenic
# coefficient with and without the local 5 kb exclusion. Keep its clustered SE.
subsets <- rna %>% filter(map %in% c("inter", "genic"), rule == "reported",
                          model %in% c("full", "no_local"), term == "ub_map") %>%
  select(map, model, n, estimate, se, lo, hi)
print(subsets)
restricted <- filter(subsets, map == "inter", model == "no_local")
claims$rna <- claim_values("map_rna_own", c("coefficient", "SE"), c(-.05, .05),
  round(c(restricted$estimate, restricted$se), 4), c(restricted$estimate, restricted$se),
  unit = "RNA model", change = "full precision")
write_precise(subsets, file.path(out, "RNA_conditioning.tsv"))

# 94q11.4  Report the control mark by its correct name
# These are differences in E. coli per mouse-fragment ratios, not direct
# measurements of a constant amount of biological material.
ub <- filter(calibration, mark == "H2AK119ub")
me1 <- filter(batches, mark == "H3K27me1")
claims$spike <- claim_values("ecoli_ub", c("mean", "lower", "upper"), c(.23, -.08, .53),
   c(ub$date_mean_diff_log2, ub$date_diff_ci95_lo, ub$date_diff_ci95_hi))
claims$mark <- claim_values("ecoli_me1", me1$collection_date, c(-.29, -.30), me1$diff_log2_mut_minus_ctrl)
print(me1)

# 94q11.5  Compare the historical fragment denominator with total covered signal
# Counts of fragments and sums of covered bins differ when fragment lengths
# differ. Keep the same normalization for the regional median and negative
# fraction. Show the original switch to stringent filtering for the aggregate.
lookup <- function(region, method, field) {
  d <- filter(regions, set == region, scale == method)
  stopifnot(nrow(d) == 1L)
  d[[field]]
}
aggregate_field <- "ratio_of_sums_mean_over_dates"
panel_J <- function(normalization) {
  c(lookup("me3late", "rnorm", aggregate_field), lookup("me3late", normalization, aggregate_field),
    lookup("quietwin", "rnorm", aggregate_field), lookup("quietwin", normalization, aggregate_field))
}
panel_M <- function(normalization, field) {
  c(lookup("pcgenes", "rnorm", field), lookup("pcgenes", normalization, field))
}
claims$J <- claim_values("fig1J", c("domains lab", "domains normalized", "quiet lab", "quiet normalized"),
   c(-.45, -.15, -.46, -.15), panel_J("depth_q30u"), panel_J("share_q30u"),
   change = "divide coverage by readable coverage")
claims$median <- claim_values("fig1M_median", c("lab", "normalized"), c(-.48, -.20),
  panel_M("depth_all", "median_lfc"), panel_M("share_all", "median_lfc"),
  change = "divide coverage by readable coverage")
claims$negative <- claim_values("fig1M_pct_negative", c("lab", "normalized"), c(87, 68),
   100 * panel_M("depth_all", "frac_negative"), 100 * panel_M("share_all", "frac_negative"),
   0, "percent negative", "divide coverage by readable coverage")
claims$aggregate <- claim_values("fig1M_aggregate", c("lab", "normalized"), c(-.31, -.01),
   panel_M("depth_q30u", aggregate_field), panel_M("share_all", aggregate_field),
   change = "all fragments and readable coverage denominator")
regional <- filter(regions, set %in% c("me3late", "quietwin", "pcgenes"))
print(select(filter(regional, set == "pcgenes"), scale, n_tested, median_lfc, frac_negative,
             ratio_of_sums_mean_over_dates))
write_precise(regional, file.path(out, "regional_scale_sensitivity.tsv"))
write_precise(bind_rows(claims), file.path(out, "regional.tsv"))
cat("Saved", length(claims), "regional and figure comparisons in", out, "\n")
