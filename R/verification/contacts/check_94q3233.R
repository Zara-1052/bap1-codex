# Rscript verification/contacts/check_94q3233.R
# Compare the reconstructed contrasts with their source measurements.
# Require exact assignments, totals, BH decisions and six-digit displays.
# 1e-11 allows arithmetic on cross-language ratios and permutation averages.
source("verification/contacts/compare.R")
current <- function(sheet) fread(file.path("94_claims/tables/final", paste0(sheet, ".tsv")))
old <- function(study, sheet, verify = FALSE) {
  folder <- if (verify) "verify/results" else "results"
  fread(file.path("../reviews/opus_audit", study, folder, paste0(sheet, ".tsv")))
}
checks <- list()
adult <- old("gst_young", "effects_aggregate")
bounds <- current("GST_bounds")
keys <- c("scale", "P13_sites", "adult_sites", "adult")
targets <- data.table(scale = c(rep("lib",4),"rel"), P13_sites = c(rep("lab_up",3),"ho_up","lab_up"),
                      adult_sites = c("lab_up","lab_up","ho_up","ho_up","lab_up"),
                      adult = c("a250917","a260404","a250724","a250724","a250917"))
targets <- merge(targets, adult[run == "P13", .(scale, P13_sites = site_set, n_P13 = n_sites, P13_upper = rep_hi)],
                 by = c("P13_sites","scale"))
targets <- merge(targets, adult[, .(scale, adult_sites = site_set, adult = run, n_adult = n_sites, adult_estimate = effect)],
                 by = c("scale","adult_sites","adult"))
targets[, upper_fraction := P13_upper / adult_estimate]
checks$bounds <- check_columns(bounds, targets, "relative P13 upper endpoint", keys,
         tolerance = 1e-11, exact = c("n_P13","n_adult"))
checks$lab <- check_columns(current("GST_laboratory_sites"),
     adult[site_set == "lab_up" & run %in% c("P12","P13") & scale == "lib",
        .(run, n_sites, n_ctrl, n_mut, effect, rep_lo, rep_hi, allocations = relabel_n, minimum_p = 1 / relabel_n)],
     "young animal contrasts", "run", tolerance = 1e-11, exact = c("n_sites","n_ctrl","n_mut","allocations"))
raw <- old("gst_scale", "v_young_perm", TRUE)[statistic %in% paste0("E_",LETTERS[1:4],"_up")]
checks$window <- check_columns(current("GST_held_windows"),
    raw[, .(sets = .N, low = min(observed), high = max(observed), assignments = unique(n_assignments),
            p_low = min(p_one_sided), p_high = max(p_one_sided)), by = test],
    "held windows", "test", tolerance = 1e-11, exact = c("sets", "assignments"))
calls <- old("gst_young", "lab_counts_run_term", TRUE)[1:2]
calls[, `:=`(gained_calls = calls - shared_with_lab, lost_calls = lab_calls - shared_with_lab)]
checks$calls <- check_columns(current("GST_run_term"), calls, "adjusting for run", "model", names(current("GST_run_term")))
# Different treatments of partial 50 bp bins affect the rounding of the result.
sampled <- old("gst_scale", "genebody_summary")[grouping == "all"]
complete <- old("gst_scale", "v_genebody_summary", TRUE)
start <- rbind(sampled[scale == "pooled_lab_tracks", .(baseline = "touched bins", baseline_n = n_genes,
                  lab = median_log2_mut_over_ctrl, lab_percent_negative = 100 * frac_genes_negative)],
              complete[pool == "pooled", .(baseline = "exact width", baseline_n = n_genes,
                  lab = median, lab_percent_negative = 100 * frac_neg)])
sides <- complete[scale == "share_reads_bedcov" & grepl("v[78]", pool),
                   .(pool, share_n = n_genes, read_share = median)]
historical <- merge(start[, temp := 1L], sides[, temp := 1L], by = "temp", allow.cartesian = TRUE)
historical[, `:=`(percent_attenuation = 100 - 100 * read_share / lab, temp = NULL)]
checks$attenuation <- check_columns(current("GST_attenuation")[endpoint == "original"],
  historical, "gene-body attenuation", c("pool","baseline"), tolerance = 1e-11, exact = c("baseline_n", "share_n"))
batch_profiles <- rbind(
  sampled[scale %in% c("share", "rnorm"), .(kind = scale, pool = batch, n_genes, median = median_log2_mut_over_ctrl,
                                      frac_negative = frac_genes_negative)],
  complete[scale %in% c("share_reads_bedcov", "bigwig_norm") & grepl("^[0-9]{6}$", pool),
           .(kind = scale, pool, n_genes, median, frac_negative = frac_neg)])
checks$by_batch <- check_columns(current("GST_by_batch"), batch_profiles,
  "adult profile medians", c("kind","pool"), tolerance = 1e-11, exact = "n_genes")
tests <- rbind(
  old("gst_scale","v_genebody_perm", TRUE)[, .(test = as.character(batch), observed, n_assignments,
   p_one_sided = n_le_observed/n_assignments, p_two_sided = n_abs_ge_observed/n_assignments)],
  old("gst_scale","v_genebody_perm_strat", TRUE)[statistic == "S_pool",
       .(test = "pooled", observed, n_assignments, p_one_sided, p_two_sided)])
checks$tests <- check_columns(current("GST_gene_tests"), tests, "gene-body permutations", "test",
                             tolerance = 1e-11, exact = "n_assignments")
weighted <- old("gst_scale", "v_p99_upmask", TRUE)
geometric <- old("gst_scale", "p99_upmask")
mask <- merge(weighted, geometric, by = c("variant", "batch"))
offsets <- dcast(mask[variant %in% c("lab_rule","minus_UP_windows")], batch ~ variant,
           value.var = c("imposed_offset_log2", "offset_imposed_log2"))
offsets <- offsets[, .(batch, complete = imposed_offset_log2_lab_rule, excluded = imposed_offset_log2_minus_UP_windows,
                      geometric = offset_imposed_log2_lab_rule, geometric_excluded = offset_imposed_log2_minus_UP_windows)]
offsets[, `:=`(total_percent = 100 - 100 * excluded / complete, geometric_percent = 100 - 100 * geometric_excluded / geometric)]
checks$offsets <- check_columns(current("GST_offset_share"), offsets,
  "masked adult gains", "batch", tolerance = 1e-11)

# Compare each exact denominator. In the original context summary eligible
# autosomes are the denominator even when an edgeR coefficient is missing.
support <- old("meth_result4","context_summary")[, .(context = fifelse(context == "cgi", "islands", context),
     eligible = tested_auto, up = edgeR_mc_up_auto, down = edgeR_mc_sig_auto - edgeR_mc_up_auto,
     rows_auto = tested_auto, sig_auto_reBH = lab_mc_sig_auto, pool_calls = edgeR_mc_sig_auto)]
reference <- fread("../reviews/opus_audit/meth_result4/results/pool_models.tsv.gz",
     select = c("context","chrom_class","mark","method","beta"))[
     chrom_class == "auto" & mark == "mc" & method == "edgeR",
     .(fit = sum(is.finite(beta))), by = context]
reference[context == "cgi", context := "islands"]
support <- merge(support, reference, by = "context")
support[, `:=`(lab_percent = 100 * sig_auto_reBH / eligible, pool_percent = 100 * pool_calls / eligible)]
checks$models <- check_columns(current("DNA_context"), support, "autosomal 5mCG denominators", "context",
     tolerance = 1e-11, exact = setdiff(names(support), c("lab_percent","pool_percent")))
info <- old("meth_result4","observed_expected")[mark == "mc" & outcome == "lab_call",
          .(model, context, observed, expected, observed_over_expected = o_over_e)]
fresh <- current("DNA_information")
fresh[, `:=`(expected = signif(expected,6), observed_over_expected = signif(observed_over_expected,6))]
checks$information <- check_columns(fresh, info, "additional control methylation term", c("model","context"))
hits <- old("meth_result4", "cgi_sex_limma_hits")
interaction <- old("meth_result4","sex_calibration")[mark == "mc" & chrom_class == "auto" & context == "cgi"]
checks$initial <- check_columns(current("DNA_initial_islands"),
 data.table(main_effect = nrow(hits), main_all_islands = sum(hits$q * 8724 / 4825 < .05),
   sex_low = min(interaction[tested == "S",calls]), sex_high = max(interaction[tested == "S",calls]),
   null_low = min(interaction[tested != "S",calls]), null_high = max(interaction[tested != "S",calls])),
 "first island tests")
sex <- rbindlist(list(
  extract = old("meth_result4","v4b_limma_extract_sex",TRUE),
  total = old("meth_result4","v8e_island_tss_sex",TRUE),
  classified = fread("verification/rna/iterations/65_context/verify/classified/v8e_island_tss_sex.tsv")),
  idcol = "depth", fill = TRUE)[mark == "mc" & context %in% c("genes","islands","tss")]
checks$sex <- check_columns(current("DNA_sex_fits"), sex, "sex and interaction contrasts",
   c("context","depth","pseudo"), c("mark","S_calls","X_calls"))
summarize_calls <- function(x) x[, .(fits = .N, sex_low = min(S_calls), sex_high = max(S_calls),
                                     null_low = min(X_calls), null_high = max(X_calls)), by = context]
ranges <- rbindlist(list(verifier = summarize_calls(sex[depth != "classified"]),
                         classified = summarize_calls(sex[depth != "total"])), idcol = "recount")
checks$ranges <- check_columns(current("DNA_sex_ranges"), ranges, "ranges after changing depth", c("recount","context"))
go <- old("meth_result4","go_summary")[1:2]
checks$go <- check_columns(current("ontology_universes"),
      go[, .(analysis = c("lab_default","lab_tested"), entries = genes, calls = significant_terms,
              default_over_tested = significant_terms[1] / significant_terms[2])],
      "ontology background", "analysis", tolerance = 1e-11, exact = c("entries","calls"))
means <- old("meth_result5","p1_direction_selected_vs_all")
checks$means <- check_columns(current("DNA_selected_means")[, .(mark, all_tested, significant,
           selected_mean_pp = signif(selected_mean_pp,6), all_mean_pp = signif(all_mean_pp,6))],
         means[, .(mark, all_tested = n_tested, significant = n_sig,
          selected_mean_pp = `sig_mean_pp (07 subtitle)`, all_mean_pp)], "gene means", "mark")
q <- old("meth_result5","p1_quadrants_selected_vs_all")
checks$q <- check_columns(current("DNA_quadrants")[, .(population, tested, positive_mc_negative_hmc, percentage = signif(percentage,6))],
     q[, .(population, tested = n, positive_mc_negative_hmc = `n_Q4 mC up/hmC down`, percentage = `pct_Q4 mC up/hmC down`)],
     "direction joint counts", "population")
odds <- old("meth_result5","p3_gst_peaks_polycomb_odds")[grepl("broad",polycomb_definition) &
                                     grepl("below threshold", comparator)]
loss <- odds[case == "MeCP2 Down"]
gain <- odds[case == "MeCP2 Up"]
expected <- loss[, .(up = sum(gain$case_polycomb, gain$case_other), down = case_polycomb + case_other,
   down_marked = case_polycomb, down_unmarked_or_other = case_other,
   percent_outside = 100 * case_other / (case_other + case_polycomb),
   OR_vs_below = case_polycomb * comp_other / (case_other * comp_polycomb),
   OR_vs_up = case_polycomb * gain$case_other / (case_other * gain$case_polycomb))]
checks$OR <- check_columns(current("GST_peak_odds"), expected, "loss enrichment and support",
    tolerance = 1e-11, exact = c("up","down","down_marked","down_unmarked_or_other"))
write_comparisons(checks, "94q3233.tsv")
