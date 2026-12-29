# Rscript verification/contacts/check_94q3738.R
# Exact labels, signs, calls and display comparisons. Preserve five
# significant digits for the activity review, published decimals for
# the peak versions. Use 1e-10 for earlier history and DNA measurements
# archived at 11–12 significant digits and their averaged values.
source("verification/contacts/compare.R")
new <- function(sheet) fread(file.path("94_claims/tables/final", paste0(sheet, ".tsv")))
old <- function(unit, sheet) fread(file.path("../reviews/opus_audit", unit, "verify/results", paste0(sheet, ".tsv")))
checks <- list()
k <- old("astra_timing","kappa")
setnames(k,c("kappa_diff","interaction","pred_common_mean_kappa"),c("difference","observed","implied"))
fields <- c("ctrl_P12","ctrl_adult","eff_P12","eff_adult","kappa_P12","kappa_adult","difference",
            "satt_df","t_lo","t_hi","z_lo","z_hi","observed","implied","algebraic_gap")
compare <- new("age_compression")
for (field in fields) set(compare,j = field,value = signif(compare[[field]],5))
k[, `:=`(excludes_zero_t = t_hi*t_lo > 0, excludes_zero_z = z_hi*z_lo > 0)]
checks$kappa <- check_columns(compare,k,"age compression","series", c(fields,"excludes_zero_t","excludes_zero_z"))
early <- new("late_early_ratios")
checks$early <- check_columns(early[, .(stage, ctrl = signif(log2_late_early_ctrl,5), lost = signif(fraction_lost,5),
                           delta = signif(effect,5))],
 k[series == "frag_RoM", .(stage = c("P12","adult"),ctrl = c(ctrl_P12,ctrl_adult),lost = c(kappa_P12,kappa_adult),
                           delta = c(eff_P12,eff_adult))], "two ratios of means", "stage")
limit <- melt(old("astra_timing","territory_density"), id.vars = c("sample","stage","gt"))
minimum <- limit[which.min(value)]
sweep <- old("astra_timing", "kappa_background_sweep")
sweep[, valid := as.logical(valid)]
sweep[, `:=`(limiting_library = minimum$sample, cap = minimum$value, feasible = valid & lam <= minimum$value)]
current <- new("age_uniform")
current[, cap := round(cap,3)]
for (field in c("diff","t_lo","t_hi","lam")) set(current,j=field,value=signif(current[[field]],5))
checks$background <- check_columns(current,sweep,"uniform removal","lam", names(current))

# Distinguish the two reports and the alternative histories.
times <- new("history_both_ages")
tracks <- fread("../investigations/nuclear/results/history_direct.tsv.gz")[mark == "ac" & model == "all_measured"]
checks$tracks <- check_columns(times[measurement == "track"],tracks,"reported history",
  c("stage","method"), c("delta","lo","hi"),tolerance=1e-10)
fragments <- old("astra_timing","history_effects")[arm == "direct" & grepl("collection", contrast, fixed = TRUE)]
fragments[, `:=`(stage = sub("^history_direct[|]collection[|]", "", contrast), method = est)]
checks$fragments <- check_columns(times[measurement == "fragments", .(stage, method, delta = signif(delta,5),
   lo = signif(lo,5), hi = signif(hi,5))], fragments, "age and arm controls", c("stage","method"), c("delta","lo","hi"))
earlier <- fread("../investigations/cohorts/results/deep_EM_evoC.tsv")
checks$shared <- check_columns(new("strand_shared_donors"),
  earlier[, .(animals = .N, tags = paste(sort(tag), collapse = ",")), by = .(condition,sex,batch,sample,em_sample)],
  "adult EM and evoC", c("sample","em_sample"))
sites <- fread("../reviews/audit_primary/agreement_sites.tsv")
checks$sites <- check_columns(new("strand_site_support"),
 sites[, .(screens = .N, minimum_sites = min(sites), maximum_sites = max(sites), mean_evoC = mean(evoC),
     mean_EM = mean(EM), mean_r = mean(r), r_low = min(r), r_high = max(r)), by = depth],
 "strand-specific agreement", "depth", tolerance = 1e-10, exact = c("screens","minimum_sites","maximum_sites"))
residual <- fread("../investigations/evoc_strands/results/scale.tsv")[
  group == "gain" & background == "other" & stat %in% c("A_after_scale","multiplier")]
residual[, spans_zero := sign(lo) != sign(hi)]
checks$scale <- check_columns(new("strand_residual"), residual, "sequence scaling", c("method","stat"),
              c("value","lo","hi","spans_zero"),tolerance = 1e-10)

runs <- old("diffbind_runs","v_counts")
checks$age <- check_columns(new("me3_age_tests")[, .(table, n, up, down, calls = called,
           down_over_up = round(loss_gain_ratio,3))], runs[grepl("_me3_",table)],
   "two H3K27me3 releases and the earlier partition","table",c("n","up","down","calls","down_over_up"))
ids <- c("adult_ub_full","adult_ub_401_v2")
checks$ub <- check_columns(new("ub_all_tested")[, .(table, n = tested, down = losses, down_pct_regions = round(percent_down,2))],
   runs[table %in% ids],"full and 401 bp denominators","table",c("n","down","down_pct_regions"))
me3 <- old("diffbind_runs","v_hetero")[table %in% ids]
state <- old("diffbind_runs","v_hetero_chromhmm")[table %in% ids]
intersections <- rbind(
  me3[, .(table, definition = "H3K27me3", n = regions_in_me3, within = down_in_me3)],
  me3[, .(table, definition = "H3K27me3 without ac", n = regions_me3_not_ac, within = down_me3_not_ac)],
  state[, .(table, definition, n = regions_in_state2, within = down_in_state2)])
intersections <- merge(intersections, me3[, .(table, losses = down)], by="table")
intersections[, `:=`(percent_down_in_class = 100 * within/n, percent_losses_in_class = 100 * within/losses)]
checks$conditional <- check_columns(new("ub_heterochromatin")[earlier == TRUE], intersections,
    "direction and class", c("table","definition"), tolerance = 1e-10, exact = c("n","within","losses"))
# Check both coordinate interpretations against row memberships, including
# the change in denominators when state 2 must cover half the interval.
records <- fread("65_histones/01_runs/tables/hetero_membership.tsv.gz")[table %in% ids]
second <- records[, {
   tests <- list(in_me3, in_me3 & !in_ac, coverage > 0, coverage * 2 >= end - start)
   list(definition = c("H3K27me3","H3K27me3 without ac","any_overlap","majority"),
        n = vapply(tests, sum, 0), within = vapply(tests, function(x) sum(down[x]), 0))
}, by = .(table,subtracted)]
checks$geometry <- check_columns(new("ub_heterochromatin"), second,"two start interpretations",
                                  c("table","subtracted","definition"))
category <- old("chipseeker","counts_coarse")
checks$promoters <- check_columns(new("1D_loss_at_promoters"),
    category[label == "adult_H2AK119ub" & cls %in% c("down","all"),
       .(losses = sum(n[cls == "down"]), tested = sum(n[cls == "all"])), by = .(promoter = cat == "Promoter")],
       "conditional loss", "promoter")
shares <- category[cls != "all" & ((label == "adult_ATAC" & cat == "Promoter") |
                              (label == "adult_H3K27me3" & cat == "Intron"))]
shares[, percent := 100 * n / N]
shares[, excess_points := percent - percent[cls == "unchanged"], by = label]
checks$shares <- check_columns(new("S6D_3C_annotations"), shares,"conditional annotation",
     c("label","cat","cls"),c("n","N","percent","excess_points"), tolerance = 1e-10, exact = c("n","N"))
write_comparisons(checks, "94q3738.tsv")
