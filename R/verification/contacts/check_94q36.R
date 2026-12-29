# Rscript verification/contacts/check_94q36.R
# Match counts, inclusion and ranks exactly. Use the historical six- or
# four-digit presentations where appropriate. The independent 39s replay
# fixes 1e-10 absolute/relative for unrounded O/E contrasts. The loss
# distribution uses 1e-13 absolute for two routes to the same probabilities.
source("verification/contacts/compare.R")
new <- function(sheet) fread(file.path("94_claims/tables/final", paste0(sheet, ".tsv")))
unit <- "../reviews/opus_audit/hic_outside_note"
old <- function(sheet) fread(file.path(unit, "verify/results", sheet))
checks <- list()
logs <- fread(file.path(unit, "results/fithic_run_logs.tsv"))[run == "fig7_100kb"]
tables <- rbindlist(lapply(paste0("v2_",logs$timepoint,"_",logs$cond,"_counts.tsv"), old))
anchor <- tables[K <= 0 & !grepl("0.1,10",bounds,fixed=TRUE),
  .(id = paste(tp,cond,sep="_"), policy = fcase(model == "as_run","q_file", model == "normalized_bias","q_corr_all",
      default = "plus_spline"), calls = anchor_calls, earlier_members = fcoalesce(as.numeric(anchor_retained),as.numeric(anchor_calls)),
      added = fcoalesce(as.numeric(anchor_new), 0), minimum = min_count_called, original = lab_anchor_calls)]
anchor[, `:=`(dropped = original - earlier_members, percent_change = 100 * (calls - original) / original)]
changes <- new("trans_calls")
checks$versions <- check_columns(changes, anchor, "updated trans tests", c("id","policy"),
      c("calls","original","earlier_members","added","dropped","percent_change"),
      tolerance = 1e-10, exact = c("calls","original","earlier_members","added","dropped"))
checks$thresholds <- check_columns(changes[policy == "q_file"], anchor[policy == "q_file"],
      "archived count threshold", "id", "minimum")
checks$bias <- check_columns(changes[policy == "q_file"],
   logs[, .(id = paste(timepoint, cond, sep = "_"), loci_discarded, loci_total,
            discarded_percent = loci_discarded * 100 / loci_total)], "flagged locus weights", "id",
   tolerance = 1e-10, exact = c("loci_discarded","loci_total"))
split <- old("v3_fig7h_split.tsv")
split[, selection := c("all","control","mutant","control_only","mutant_only","both")]
checks$origin <- check_columns(new("trans_origin")[, .(selection, n = n_finite, weakened = lost, strengthened = gained,
  frac_weakened = round(fraction_weaker,3), median_log2 = round(median_log2,3),
  log2_ratio_of_summed_OE = round(log2_ratio_sums,3), median_count)],
  split[, !"set"], "genotype split", "selection")
dev <- fread(file.path(unit,"results/trans_doe/fig7h_ring_counts.tsv"))[
     set %in% c("q_file_selected_at_P13","q_corr_all_selected_at_P13")]
dev[, `:=`(policy = sub("_selected_at_P13$", "", set), fraction_weaker = lost / n_finite)]
checks$development <- check_columns(new("trans_P13_selection"), dev, "P13-selected alternatives", "policy",
       c("n_ring_pairs","n_finite","lost","gained","zero","fraction_weaker"),
       tolerance = 1e-10, exact = c("n_ring_pairs","n_finite","lost","gained","zero"))
pooled <- old("v4_symmetric_selection.tsv")[pooled_min %in% c(15,20)]
brackets <- new("trans_brackets")
for (field in c("frac_weakened","median_log2","log2_sum_OE")) set(brackets, j = field, value = round(brackets[[field]],3))
for (field in c("raw_share_ctrl","depth_share_ctrl")) set(brackets, j = field, value = round(brackets[[field]],4))
checks$brackets <- check_columns(brackets, pooled, "bracketing count cutoffs", "pooled_min")
mouse <- old("v6_replicate_direction.tsv")
effects <- mouse[, {
   x <- mean_OE
   allocated <- combn(seq_along(x), 3, function(i) log2(mean(x[i]) / mean(x[-i])))
   ratio <- log2(mean(x[geno == "mut"]) / mean(x[geno == "ctrl"]))
   list(n_ctrl = sum(geno == "ctrl"), n_mut = sum(geno == "mut"),
        max_mut = max(x[geno == "mut"]), min_ctrl = min(x[geno == "ctrl"]),
        log2_contrast = ratio, assignments = length(allocated), separated_p = mean(allocated <= ratio))
}, by = pooled_min]
checks$mouse <- check_columns(new("trans_per_mouse"), effects, "per-mouse allocations", "pooled_min",
    tolerance = 1e-10, exact = c("n_ctrl","n_mut","assignments","separated_p"))
prior <- "../reviews/opus_audit/offset_consumers"
legacy <- fread(file.path(prior,"results/q2_sensitivity.tsv"))[scope == "span"]
checks$legacy <- check_columns(new("legacy_TAD")[, `:=`(pearson = signif(pearson,4), spearman = signif(spearman,4))],
                  legacy, "earlier TAD grid", "offset_removed")
crossover <- fread(file.path(prior, "verify/results/v3_q2_hic.tsv"))[scope == "span" & factor_removed %in% c(-.300,-.325)]
current <- new("legacy_TAD_majority")
for (field in c("factor_removed","pearson","spearman","frac_gain")) set(current, j = field, value = round(current[[field]],5))
checks$crossover <- check_columns(current, crossover, "majority gain transition", "factor_removed")

# Recover the tied rows from the archived independent full-depth values.
# This additional exact-size comparison was not in the original report.
pixel <- old("v4_ring_anchor_pixels.tsv.gz")
cut <- new("trans_equal_size")
first <- pixel[pooled > 18]
ties <- pixel[pooled == 18]
checks$ties <- check_columns(new("trans_tied_pairs"), ties, "eligible tie rows", c("i","j"),
  tolerance = 1e-10, relative = 1e-10, exact = c("c_ctrl","c_mut","pooled"))
# Verify the sharp ratio extrema by iteratively selecting tied rows
# at the current ratio and testing for a strictly improving exchange.
extreme <- function(k, high) {
   ratio <- 1
   for (iter in 1:100) {
     key <- ties$oe_mut - ratio * ties$oe_ctrl
     ids <- head(order(key, decreasing = high), k)
     y <- sum(first$oe_mut) + sum(ties$oe_mut[ids])
     x <- sum(first$oe_ctrl) + sum(ties$oe_ctrl[ids])
     if (abs(ratio - y/x) <= 1e-14) {
       stopifnot(if (high) min(key[ids]) >= max(key[-ids]) else max(key[ids]) <= min(key[-ids]))
       return(log2(y / x))
     }
     ratio <- y / x
   }
   stop("No optimum for ", k, " selected ties")
}
limits <- rbindlist(lapply(c(484,488,507), function(n) {
  k <- n - nrow(first)
  weight <- ifelse(pixel$pooled > 18, 1, ifelse(pixel$pooled == 18,k/nrow(ties),0))
  stopifnot(sum(weight) == n)
  negative <- sum(first$log2 < 0)
  a <- sum(ties$log2 < 0)
  b <- nrow(ties) - a
  data.table(n_finite = n, certain = nrow(first), ties = nrow(ties), slots = k,
       lowest_fraction = (negative + max(0,k-b))/n,
       highest_fraction = (negative + min(k,a))/n,
       expected_fraction = (negative + a*k/nrow(ties))/n,
       median_low = median(c(first$log2, sort(ties$log2)[seq_len(k)])),
       median_high = median(c(first$log2, tail(sort(ties$log2), k))),
       log2_expected_sums = log2(weighted.mean(pixel$oe_mut, weight) / weighted.mean(pixel$oe_ctrl, weight)),
       summed_low = extreme(k,FALSE), summed_high = extreme(k,TRUE))
}))
checks$exact <- check_columns(cut, limits, "exact sample size limits", "n_finite",
       tolerance = 1e-10, exact = c("certain","ties","slots"))
k <- 484L - nrow(first)
added <- 0:k
mass <- choose(sum(ties$log2 < 0),added) * choose(sum(ties$log2 >= 0), k-added) / choose(nrow(ties),k)
checks$distribution <- check_columns(new("trans_loss_distribution"),
   data.table(added_losses = added, probability = mass, fraction = (sum(first$log2 < 0) + added)/484),
   "all numbers of additional losses", "added_losses", tolerance = 1e-13)
write_comparisons(checks, "94q36.tsv")
