# Rscript verification/contacts/check_31n.R
# All original cardinalities, positions and published rounded fields exact,
# 1e-12 absolute error on serialized tail and odds values.
source("31_panels/panel_intervals.R")
source("verification/contacts/compare.R")
root <- file.path(Sys.getenv("LAB_RS", "/data2/rs_256"), "workdir/overlap/runs")
folder <- "31_panels/historical"
all <- fread(file.path(folder, "capped_inputs.tsv.gz"))
checks <- list()
for (name in unique(all$set)) {
    path <- file.path(root, "261101_inputs_capped/beds", paste0(name, ".bed"))
    ref <- read_autosomes(path)
    setorderv(ref, bed_key)
    d <- all[set == name]
    setorderv(d, bed_key)
    checks[[name]] <- check_columns(d, ref, paste(name, "staged regions"))
}
round_labels <- function(d) {
    d[, `:=`(expected = round(expected, 2L), null_mean = round(null_mean, 2L), log2OR = round(log2OR, 4L),
             log2FE = round(log2FE, 4L), z = round(z, 3L))]
    d
}
# Fifteen TAD records use the earlier available sufficient statistics
# documented in 31o. All other October targets are recomputed directly.
october <- round_labels(fread(file.path(folder, "october_from_counts.tsv")))
differences <- fread(file.path(folder, "october_tad_changes.tsv"))
stopifnot(sum(october$supplied) == 15L, all(differences[supplied == FALSE, original_hits == whole_hits]))
checks[["non_domain"]] <- check_columns(
    differences[supplied == FALSE, .(QuerySet, TargetSet, hits = whole_hits, target = whole_target)],
    differences[supplied == FALSE, .(QuerySet, TargetSet, hits = original_hits, target = original_target)],
    "unaffected October inputs")
keys <- c("QuerySet", "TargetSet")
for (group_id in unique(october$group)) {
    ref <- fread(file.path(root, "261026_loops_diffhic3x3", group_id, paste0(group_id, "_combined_results.csv")))
    checks[[group_id]] <- check_columns(october[group == group_id], ref, group_id, keys, tolerance = 1e-12,
                                      exact = setdiff(names(ref), c("padj", "p_perm")))
}
previous <- fread(file.path(root, "261026_loops_diffhic3x3/Fig1_HM_in_loops/Fig1_HM_in_loops_combined_results.csv"))
checks[["spatial"]] <- check_columns(fread(file.path(folder, "october_spatial.tsv")), previous,
    "October stored draws and covered-base effects", keys,
    fields = c("observed", "log2OE_perm", "padj", "log2FE", "log2OR", "jaccard"),
    tolerance = 1e-12, exact = c("observed", "log2OE_perm"))
summits <- round_labels(fread(file.path(folder, "december_summits.tsv")))
ref <- fread(file.path(root, "261206_TAD_chr1chr2_fix/HM_in_TAD_cmpt_summit/HM_in_TAD_cmpt_summit_combined_results.csv"))
checks[["summits"]] <- check_columns(summits, ref, "December summit comparison", keys,
                                     tolerance = 1e-12, exact = setdiff(names(ref), c("padj", "p_perm")))
write_comparisons(checks, "31n_historical_runs.tsv")
