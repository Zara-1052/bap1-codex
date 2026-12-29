# Rscript verification/contacts/check_94q2831.R
# Recompute the extrema and denominator checks from the source reductions.
# Exact decisions and identities. Use 1e-10 for means and covariances,
# and the source's own printed precision for rounded comparisons.
source("verification/contacts/compare.R")
root <- "94_claims/tables/final"
get_new <- function(name) fread(file.path(root, paste0(name, ".tsv")))
pc <- "../investigations/ub_composition"
audit <- "../reviews/opus_audit"
archived <- function(unit, file, verifier = FALSE) {
  path <- if (verifier) "verify/results" else "results"
  fread(file.path(audit, unit, path, paste0(file, ".tsv")))
}
checks <- list()
# Map models and tails
reference <- rbindlist(list(
 fread(file.path(pc, "results/map_density_residual.tsv"))[, .(model = "control density spline", split = map_dates,
   a = R2_density_on_A, b = R2_density_on_B, residual_r = r_residuals_A_vs_B)],
 archived("igg_new", "mb_bchange_models")[, .(model = predictor, split = map_dates,
   a = R2_on_A, b = R2_on_B, residual_r = r_residuals_A_vs_B)],
 fread("../reviews/opus_redteam/results/claim3_background_model.tsv")[, .(model = features,
   split = pair_a, a = R2_a, b = R2_b, residual_r = r_resid)]))
candidate <- get_new("residual_pairs")
for (frame in list(candidate,reference)) setnames(frame, c("a","b"), c("first_R2","second_R2"))
checks$maps <- check_columns(candidate, reference, "disjoint map correlations",
                              c("model", "split"), tolerance = 1e-10)
checks$IgG <- check_columns(get_new("IgG_flatness"), archived("igg_new", "mb_shape_masked", TRUE),
  "IgG masks", "variant", names(get_new("IgG_flatness")), tolerance = 1e-10, exact = "n")
summary <- file.path(pc, "specific/results/summary")
regions <- fread(file.path(summary, "tails_summary.tsv"))[subset == "me3_no_active" & ref == "q01" &
   direction == "loss" & rank == "raw" & tmin == 10 & tail == .05 & cre == "cre_excluded"]
peaks <- fread(file.path(summary, "diffbind_heldout_summary.tsv"))[ref == "q01" &
   direction == "loss" & rank == "raw" & tmin == 10]
expected <- data.frame(peak = c(regions$held, peaks[null == "peaks",held]),
                       quiet = c(regions$quiet_held, peaks[null == "primary_Tmatched",held]))
checks$tails <- check_columns(get_new("separate_tail_populations")[version == "earlier",
                 .(peak = round(peak, 4), quiet = round(quiet, 4))], expected, "two historical loss tails")
# Activity comparisons
deciles <- fread("../reviews/opus_redteam/results/claim2_decile_effects.tsv")[
   grepl("by control ac_cpm decile$", table) & decile %in% c(1, 10)]
profile <- melt(deciles, id.vars = c("table", "decile"), measure.vars = c("body_all","body_sub","body_mono","body_di","ring_all"),
                 variable.name = "measurement", variable.factor = FALSE)
expected <- dcast(profile, table + measurement ~ decile)
setnames(expected, c("1", "10"), c("low", "high"))
checks$length <- check_columns(get_new("length_endpoints"), expected, "fragment length endpoints",
                    c("table", "measurement"), tolerance = 1e-12)
granule <- fread("../reviews/opus_redteam/results/claim2_element_granule_share.tsv.gz")
sites <- fread(file.path(root, "granule_sites.tsv.gz"))
checks$cells <- check_columns(sites[id %in% granule$id], granule, "granule atlas fraction",
           "id", fields = c("granule_share", "p63_counts"), tolerance = 1e-12, exact = "p63_counts")
support <- get_new("granule_support")
stopifnot(nrow(sites) == 19050, support$measured == 17831L, support$at_least_half == 17813L,
          support$exactly_half == 1L)
spike <- fread(file.path(pc, "spike/results/expansion/replicate_duplicates.tsv"))
checks$spread <- check_columns(get_new("spike_spread"),
  spike[quantity == "replicate SD from same-date duplicates", .(mark, sd_estimate = value)],
  "same-day spread", "mark", tolerance = 1e-12)
esc <- fread(file.path(pc, "esc_control/results/pair_effects.tsv"))
checks$esc <- check_columns(get_new("ESC_folds"),
  esc[mark == "ub" & mode == "all" & mask == "esc" & group %in% c("quiet", "active"),
    .(pair, group, fold = 2^log2_rx, fly_only = 2^log2_fly)], "ESC calibration", c("pair", "group"), tolerance = 1e-12)

# Check all four pairs and their mean in the three low-acetylation groups.
zones <- archived("me3_matching", "v_classes", TRUE)
zones <- zones[cls %in% c("active", "quiet_inter", "quiet_genic", "ub_other") & overlay %in% c("up", "none")]
zones <- dcast(zones, pair + cls ~ overlay, value.var = c("me3_E", "ac_ctrl_enrich_log2"))
fresh <- get_new("low_activity_pairs")
for (key in setdiff(names(zones), c("pair", "cls")))
  set(fresh, j = key, value = as.numeric(sprintf("%.5g", fresh[[key]])))
checks$zones <- check_columns(fresh, zones, "four pairs and class baselines", c("pair", "cls"))
weights <- archived("me3_matching", "v_crosscheck", TRUE)[
   contrast %in% c("up-vs-none", "converse:all_active"),
   .(estimate = mean(adj)), by = .(contrast, part, spec)]
checks$shift <- check_columns(get_new("active_crosscheck"), weights,
  "cross-application of adjustment methods", c("contrast", "part", "spec"), tolerance = 5e-6)
reference <- archived("crossmark_diffbind", "deseq_refs_verify_indepfilter", TRUE)
calls <- get_new("4C_4H_calls")
checks$contrasts <- check_columns(calls, reference[mapq == "q15"], "4C and 4H calls",
          c("panel", "reference", "mapq", "design"), fields = c("n", "up", "down"))
checks$excess <- check_columns(get_new("4C_4H_dates"),
   archived("crossmark_diffbind", "excess_by_date_verify", TRUE)[mapq == "q15"],
   "date effects", c("mark", "mapq", "date"), tolerance = 1e-12)

# Independent quantities behind final qualifications.
ring <- archived("ring1b_propagation", "phenotype_ub_sites_verifier", TRUE)[
             startsWith(contrast, "p") & counts == "frag_dedup"]
checks$ring <- check_columns(get_new("RING1B_centres")[version == "historical"],
  ring, "gain summit inside a RING1B peak", "contrast", fields = c("n_gain", "n_other", "mean_gain", "mean_other"),
  exact = c("n_gain","n_other"), tolerance = 5e-5)
counts <- archived("ring1b_propagation", "refit_summary", TRUE)
direct <- get_new("RING1B_calls")[route == "direct"]
checks$recount <- check_columns(direct,
   counts[design == "3rep_labelled" & counts %in% direct$counts & norm %in% direct$norm],
   "direct fragment fits", c("norm", "counts"), c("up", "down"))
me3 <- archived("diffbind_runs", "v_counts", TRUE)
checked <- get_new("full_H3K27me3")
checks$directions <- check_columns(checked, me3[table %in% checked$table], "width-specific me3",
    "table", c("n", "up", "down"))
old <- archived("atac_counts", "v13_de_asrun", TRUE)
checks$ATAC <- check_columns(get_new("ATAC_units"), dcast(old, libsize + regions ~ counts, value.var = "sig"),
    "read and fragment calls", c("libsize", "regions"))
summits <- get_new("ATAC_summits")
stopifnot(summits$rows == 80061L, summits$merged == 726L, summits$up == 55L, summits$down == 30L,
          round(get_new("ATAC_full")$down_percent, 2) == 5.48)
pca <- get_new("cross_mark_PCA")
pca[, `:=`(panel = ifelse(analysis == "K27me3_inK27ac", "4C", "4H"),
          sites = ifelse(subset == "all_tested", "all", "lab_sig"))]
recorded <- archived("crossmark_diffbind", "pca_verify", TRUE)[pc %in% 1:2 & panel %in% c("4C", "4H")]
checks$PCA <- check_columns(pca[, .(panel, sites, n_sites, pc, abs_r_genotype = round(abs_r_genotype, 3),
     r2_date = round(r2_collection_date, 3))], recorded,
    "PCA axes", c("panel","sites","pc"), fields = c("n_sites", "abs_r_genotype", "r2_date"))
panels <- get_new("state_scale")
states <- archived("chromhmm", "state_genotype_scale")[panel %in% panels$panel]
checks$states <- check_columns(panels, states, "heatmap versions", c("mark", "panel", "region"),
     fields = c("lab_pooled", "depth_pooled", "depth_dates_negative"), exact = "depth_dates_negative", tolerance = 5e-5)
tss <- archived("chromhmm", "tss_location")
checks$promoter <- check_columns(get_new("bivalent_promoters"), tss[tss_set == "protein_coding" & state == "S3_bivalent"],
   "promoter overlap", c("tss_set", "state"), fields = c("segments", "segments_within_1kb"))
for (region in c("me3late", "pcgenes")) {
  source <- archived("parmar_method", paste0(region, "_call_summary"))
  measurements <- get_new("inferred_regions")[regions == region]
  checks[[region]] <- check_columns(measurements, source[scale %in% measurements$scale], region,
    "scale", c("n_tested", "down_adjP05", "up_adjP05"))
  y <- archived("parmar_method", paste0(region, "_global_ratio_sweep"))
  checks[[paste0(region, "_cross")]] <- check_columns(get_new("crossover")[regions == region],
     y[, .(last_more_down = max(c_log2_mut_total_vs_depth[down_adjP05 > up_adjP05]),
           first_more_up = min(c_log2_mut_total_vs_depth[down_adjP05 < up_adjP05]))],
     paste(region, "crossing"), tolerance = 1e-12)
}
write_comparisons(checks, "94q2831.tsv")
