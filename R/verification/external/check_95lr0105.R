# Rscript verification/external/check_95lr0105.R
# Compare unrounded tables before inspecting the original printed strings.
# Decimal exports in 55 and 59 have 11 significant digits. Allow 6e-11
# relative and 1e-10 absolute for averages of previously rounded contrasts.
# 79 has 12 digits. Peak membership, gene calls and displayed strings are exact.
source("verification/core/compare.R")
suppressPackageStartupMessages(library(dplyr))
d <- "95_lab_review/tables"
fig <- "95_lab_review/figures"
fetch <- function(name) read_tsv(file.path(d, paste0(name, ".tsv")))
checks <- list()
pairs <- c("F1","F2","M1","M2")
reference <- read_tsv("../investigations/regulatory_dna/results/gain_quadratic_main_effects.tsv.gz") %>%
    filter(contrast == "KR_vs_Ac", endpoint == "total_adult",
        (mode == "core" & model == "calibrated") | (mode == "common" & model %in% c("full", "calibrated"))) %>%
    mutate(analysis = ifelse(model == "full", "full", mode),
           arm = recode(arm, case = "KR", other = "Ac"))
ub <- read_tsv("../investigations/masking/results/rematch_ub_6_estimates.tsv.gz") %>%
    filter(scenario == "read_only", term == "total_adult") %>% mutate(analysis = "positive")
dyads <- read_tsv("../verification/figure_data.tsv") %>%
    mutate(analysis = "shared", assay = sub("_d_.*", "", item), metric = sub(".*_d_", "", item))
shared <- filter(dyads, item == "T_d_mean")
means <- bind_rows(reference, ub, shared) %>% filter(arm != "difference") %>%
    transmute(analysis, arm, points = value)
cells <- read_tsv(file.path(fig,"means.tsv"))
checks$means <- compare_tables(cells[names(means)], means, "plotted averages", c("analysis","arm"),
                               "points", 1e-10, 6e-11)
gaps <- bind_rows(reference, ub) %>% filter(arm == "difference") %>% transmute(analysis, gap = value)
gaps <- bind_rows(gaps, data.frame(analysis = "shared", gap = shared$value[shared$arm=="KR"]-
                                                           shared$value[shared$arm=="Ac"]))
signed <- read_tsv(file.path(fig,"gaps.tsv"))
checks$gaps <- compare_tables(signed[names(gaps)], gaps, "KR minus Ac", "analysis","gap",1e-10,6e-11)
individual <- read_tsv("../investigations/masking/results/rematch_ub_6_assignments.tsv.gz") %>%
    filter(scenario == "read_only", arm != "difference") %>% mutate(pair = paste0(test_sex,3L-adult)) %>%
    group_by(arm, pair) %>% summarise(analysis = "positive", points = mean(total_adult), .groups = "drop")
points <- bind_rows(reference, shared) %>% filter(arm != "difference") %>%
    select(analysis, arm, all_of(pairs)) %>% tidyr::pivot_longer(all_of(pairs),
                                        names_to = "pair", values_to = "points") %>% bind_rows(individual)
plot <- read_tsv(file.path(fig,"positions.tsv"))
checks$positions <- compare_tables(plot[names(points)], points, "40 physical pairs",
                                  c("analysis","arm","pair"),"points",1e-10,6e-11)
all_pairs <- dyads %>% select(arm, assay, metric, all_of(pairs)) %>%
    tidyr::pivot_longer(all_of(pairs), names_to = "pair", values_to = "estimate")
checks$shared <- compare_tables(fetch("shared_pairs")[names(all_pairs)], all_pairs,
                               "same CpG pairs",c("arm","assay","metric","pair"), "estimate", 1e-12, 6e-12)
ests <- fetch("strand_effects")
fields <- c("arm","assay","metric","value")
checks$shared_means <- compare_tables(ests[fields],dyads[fields],"same CpG means",
                                      fields[1:3],"value",1e-12,6e-12)
printed <- read_tsv(file.path(fig, "printed_estimates.tsv"))
for (field in c("KR","Ac","gap")) {
    values <- printed[printed$column == field, ]
    stopifnot(all(values$value == signed[[field]][match(values$analysis, signed$analysis)]))
}
# The second page separates the earlier cap from the later full widths.
old <- read_tsv("../reviews/audit_contacts/replacement/estimates.tsv") %>%
    filter(query == "K119ub_up", target == "A_cmpt", spec == "all_tested") %>%
    transmute(version = "cap", hits, n, comparison_hits, comparison_n, log2OR)
new <- read_tsv("../paper/fullpeaks/effects.tsv") %>%
    filter(query == "K119ub_up", target == "A_cmpt", rule == "paper") %>%
    transmute(version = "full", hits, n, comparison_hits = other_hits, comparison_n = others, log2OR)
compartment <- fetch("compartment_rates")
checks$contact <- compare_tables(compartment, bind_rows(old, new), "cap and full widths", "version",
                                 "log2OR",1e-10)
recur <- read_tsv("../reviews/final/histone/enrichment.tsv") %>%
    filter(norm == "none", scope == "all", group == "dn", response == "dn")
rates <- fetch("loss_rates")
for (selected in c(TRUE, FALSE)) {
    target <- if (selected) select(recur,region,n,losses=hits) else select(recur,region,n=ref_n,losses=ref_hits)
    checks[[paste("loss",selected)]] <- compare_tables(rates[rates$normal_loss==selected, names(target)], target,
                                                     paste("loss",selected),"region")
}
switches <- fetch("changed_decisions")
all_old <- read_tsv("../reviews/final/coordinates/changed_calls.tsv") %>%
    mutate(collection = paste(stage, unit, sep = "_"))
checks$switches <- compare_tables(switches, all_old[names(switches)], "call switches",
     c("collection","row_id","mark"),c("original_q","endpoint_q","q"),atol=1e-10)
peak <- read_tsv("../reviews/final/coordinates/plot_peaks.tsv") %>% filter(mark == "mc") %>%
    select(Annotation=group,n,higher,lower)
checks$peak <- compare_tables(fetch("peak_calls"),peak,"peak decisions","Annotation")
nearest <- read_tsv("../reviews/final/eligibility_joint.tsv") %>% filter(population == "all joint symbols",
                                 first == "GST_nearest_gain", second == "cg_coordination") %>%
    transmute(gain_hits=both, gains=both+only_first, other_hits=only_second,
              others=only_second+neither, odds=conditional_odds)
local <- read_tsv("../reviews/final/coordinates/gst_confirmed.tsv") %>% filter(method == "all") %>%
    transmute(gain_hits=gain_joint, gains=gain_n, other_hits=rest_joint, others=rest_n, odds,
              genomic_lo=odds_low, genomic_hi=odds_high)
gst <- fetch("gst_versions")
checks$nearest <- compare_tables(gst[gst$definition=="nearest",names(nearest)],nearest,"nearest",
                                 numeric_fields="odds",rtol=6e-10)
checks$local <- compare_tables(gst[gst$definition=="local", names(local)],local,"restored local",
                               numeric_fields = c("odds","genomic_lo","genomic_hi"), atol=2e-14)
hits <- fetch("interaction_hits")
prior <- read_tsv("verification/rna/reports/interactions.tsv") %>%
    rename(young=early, larger_early=earlier_larger, opposite_signs=opposite)
checks$hits <- compare_tables(hits, prior,"interaction genes","gene_id")
save_comparison(do.call(rbind,checks), "verification/external/95lr0105.tsv")
