# 94_claims/section_94q30_adjacent_marks.R
# Which H3K27me3 gains are specific to active peaks or to acetylation loss?
# Unit    An H2AK119ub class, H3K27me3 library pair, or reference-specific fitted test
# Inputs  23 matched comparisons and 65 cross-mark fits, MAPQ 15 unless noted
# Outputs 94_claims/tables/final/ with the raw and conditional contrasts behind the closing report
# From research/R run   Rscript 94_claims/section_94q30_adjacent_marks.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "94_claims/tables/final"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
original <- "23_active_domains/tables/runs/historical"
cross <- "65_histones/02_crossmark/tables"
raw <- read.delim(file.path(original, "v_raw.tsv"))
classes <- read.delim(file.path(original, "v_classes.tsv"))
adjusted <- read.delim(file.path(original, "v_strat.tsv"))
rebalanced <- read.delim(file.path(original, "v_crosscheck.tsv"))
contrasts <- read.delim("23_active_domains/tables/plot_comparisons.tsv")
q15 <- read.delim(file.path(cross, "mean_excess.tsv")) %>% filter(mapq == "q15")
dates <- read.delim(file.path(cross, "excess_by_date.tsv")) %>% filter(mapq == "q15")

# 94q30.1  Separate four numbered pairs from three collection dates
# Pairs 3 and 4 share their date. Compare their mean with the broader
# four-pair estimate before interpreting the April-only result.
date_values <- raw %>% group_by(date) %>% summarise(pairs = n(), up = mean(E_up), none = mean(E_none),
      excess = up - none, .groups = "drop")
print(date_values)
write_precise(date_values, file.path(out, "H3K27me3_by_date.tsv"))

# 94q30.2  Two different treatment choices
# Question 1 compares ub-gained with no-call active bins. Question 2
# compares acetylation loss with stable acetylation at balanced ub change.
# The reported range spans methods. It is not an uncertainty interval.
plotted <- contrasts %>% group_by(question, version, method) %>%
  summarise(estimate = mean(estimate), .groups = "drop")
verifier <- rebalanced %>% filter(contrast %in% c("up-vs-none", "converse:all_active")) %>%
  group_by(contrast, part, spec) %>% summarise(estimate = mean(adj), .groups = "drop")
additional <- adjusted %>% filter(comparator == "none") %>%
  group_by(spec) %>% summarise(estimate = mean(excess), .groups = "drop")
candidate <- c(filter(plotted, version == "Historical", startsWith(question, "H2"),
                      method == "Entropy balancing")$estimate,
               filter(additional, startsWith(spec, "nonac_"))$estimate)
converse <- filter(verifier, contrast == "converse:all_active")
reported <- data.frame(question = c("ub gain", "acetylation loss"),
   low = c(min(candidate), min(converse$estimate)), high = c(max(candidate), max(converse$estimate)))
print(reported)
print(filter(plotted, startsWith(question, "H3K27ac")))
write_precise(plotted, file.path(out, "active_pair_methods.tsv"))
write_precise(verifier, file.path(out, "active_crosscheck.tsv"))
write_precise(additional, file.path(out, "active_covariates.tsv"))
write_precise(reported, file.path(out, "active_method_endpoints.tsv"))

# 94q30.3  Use the active class as baseline for the acetylation fold difference
# First subtract within each class and pair. Then express the difference in
# mean log2 acetylation enrichment as a linear ratio to the active class.
profiles <- classes %>% filter(overlay %in% c("up", "none"),
                   cls %in% c("active", "quiet_inter", "quiet_genic", "ub_other")) %>%
  select(pair, cls, overlay, me3_E, ac_ctrl_enrich_log2) %>%
  tidyr::pivot_wider(names_from = overlay, values_from = c(me3_E, ac_ctrl_enrich_log2)) %>%
  mutate(excess = me3_E_up - me3_E_none)
excess <- profiles %>% group_by(cls) %>%
  summarise(raw = mean(me3_E_up), none = mean(me3_E_none), difference = mean(excess),
            positive = sum(excess > 0), ac = mean(ac_ctrl_enrich_log2_up), .groups = "drop") %>%
  mutate(active_over_class = 2^(ac[cls == "active"] - ac))
print(excess)
write_precise(profiles, file.path(out, "low_activity_pairs.tsv"))
write_precise(excess, file.path(out, "low_activity_comparison.tsv"))

# 94q30.4  Keep the two cross-mark directions separate
# 4C measures H3K27me3 at control H3K27ac peaks. 4H reverses the marks.
# Compare each target with the flanks, remote regions and its closure
# reference. The flanks themselves may carry a substantial response.
models <- c("K27me3_inK27ac", "K27ac_inK27me3")
calls <- bind_rows(lapply(models, function(model) {
   read.delim(file.path(cross, "models/lab_q15", model, "specificity_filtered.tsv"))
})) %>% mutate(up_per_down = up / down)
print(select(calls, panel, reference, design, n, up, down, up_per_down))
check <- dates %>% group_by(mark) %>% summarise(across(c(target, flank, remote, excess_vs_flank,
                excess_vs_remote, excess_vs_closure), mean), .groups = "drop")
print(check)
print(select(filter(dates, mark == "H3K27ac"), date, excess_vs_flank))
# Quiet bins from the independent audit and the local flanks are two
# different backgrounds even when their average changes look similar.
auditor <- read.delim(file.path(cross, "audit_shares.tsv")) %>%
  filter(mark == "H3K27ac", cls %in% c("inK27me3", "quiet"))
print(auditor)
write_precise(calls, file.path(out, "4C_4H_calls.tsv"))
write_precise(check, file.path(out, "4C_4H_changes.tsv"))
write_precise(auditor, file.path(out, "4H_quiet.tsv"))
write_precise(dates, file.path(out, "4C_4H_dates.tsv"))
stopifnot(max(abs(check$target - q15$target[match(check$mark, q15$mark)])) < 1e-12)
cat("Saved mark, reference and direction comparisons in", out, "\n")
