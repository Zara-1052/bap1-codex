# Rscript verification/contacts/check_31d.R
# Reconstruct every geometry assignment and label-test family. Require
# exact rounded statistics and counts, 1e-12 on unrounded simulated P values,
# and 1e-10 for independently calculated log odds, intervals and exact tails.
source("31_panels/panel_intervals.R")
source("verification/contacts/compare.R")
folder <- "31_panels/tables"
prior <- "../reviews/synthesis_contacts"
snap <- file.path(prior, "data/lab")
run <- file.path(Sys.getenv("LAB_RS", "/data2/rs_256"), "workdir/overlap/runs")
today <- file.path(run, "261220_HM_in_cmpt_fullpeak")
loop_folder <- file.path(run, "261220_loops_2E")
tables <- fread(file.path(folder, "label_tests.tsv"), na.strings = "NA")
change <- fread(file.path(folder, "label_changes.tsv"), na.strings = "NA")
books <- readRDS(file.path(folder, "paper_peaks.rds"))
panels <- readRDS(file.path(folder, "panel_regions.rds"))
checks <- list()
# Bed files can have several identical annotations. Compare the sorted
# multisets with every duplicate, before applying the permutation mask.
for (stage in names(books)) for (mk in names(books[[stage]])) for (kind in c("tested", "up", "down")) {
    d <- books[[stage]][[mk]]
    keep <- if (kind == "tested") rep(TRUE, nrow(d)) else d$sign == if (kind == "up") 1L else -1L
    stem <- paste0(stage, "_", mk, "_", kind)
    fn <- paste0(mk, "_", kind, ".bed")
    for (version in c("annotation", "live")) {
        x <- peak_regions(d[keep], if (version == "annotation") "summit" else "archive_full")
        archive <- if (version == "annotation") file.path(snap, paste0(stem, ".bed.gz")) else
            file.path(today, if (stage == "adult") "beds_adult" else "beds_P13", fn)
        y <- read_autosomes(archive)
        setorderv(x, bed_key)
        setorderv(y, bed_key)
        id <- paste(stem, version)
        checks[[id]] <- check_columns(x, y, id)
    }
}
w <- fread(file.path(folder, "annotation_widths.tsv"))
checks[["widths"]] <- check_columns(w, fread(file.path(prior, "checks/lab_widths.tsv")),
    "annotation multiplicity", c("stage", "assay", "set"), fields = names(w))
a <- change[panel != "2E" & geometry != "live", .(stage, query = QuerySet, target = TargetSet,
    geometry = ifelse(geometry == "annotation", "staged", "full"), n = n_query, hits = observed,
    other_n = n_universe - n_query, other_hits = n_target_in_universe - observed,
    log2OR, live_log2OR = initial, change_vs_live, sign_diff)]
checks[["cells"]] <- check_columns(a, fread(file.path(prior, "checks/geometry.tsv")),
    "annotation and full panel cells", c("stage", "query", "target", "geometry"),
    exact = c("n", "hits", "other_n", "other_hits"), tolerance = 1e-10)
b <- change[panel == "2E" & geometry != "live", .(mark, query = QuerySet, target = TargetSet,
    geometry, query_n = n_query, query_hits = observed, other_n = n_universe - n_query,
    other_hits = n_target_in_universe - observed, log2_OE = log2FE, log2_OR = log2OR, chr_lo, chr_hi,
    p_doubled_exact = exact_p, lab_q_annotation = q_annotation, lab_log2_OR = initial,
    q_six = exact_adj, q_24, sign_changed = sign_diff,
    within_mark_call_changed = (exact_adj < .05) != (q_annotation < .05), magnitude_difference = change_vs_live)]
checks[["refresh"]] <- check_columns(b, fread("../synthesis/hic/compare.tsv"), "December 20 panel 2E",
    c("query", "target", "geometry"), exact = c("query_n", "query_hits", "other_n", "other_hits"), tolerance = 1e-10)
c2 <- change[panel == "2E" & geometry != "live", .(query = QuerySet, target = TargetSet, geometry,
    n = n_query, hits = observed, N = n_universe, all_hits = n_target_in_universe, OR_log = log2OR,
    p_perm, exact_p, adj = padj, exact_adj)]
checks[["permutations"]] <- check_columns(c2, fread("../synthesis/hic/replay.tsv"), "2E shuffle rerun",
    c("query", "target", "geometry"), exact = c("n", "hits", "N", "all_hits"), tolerance = 1e-12)
rounded_release <- function(x) {
    d <- copy(x)
    d[, `:=`(expected = round(expected, 2), log2FE = round(log2FE, 4), log2OR = round(log2OR, 4),
              z = round(z, 3), null_mean = round(null_mean, 2))]
    d
}
compare_family <- function(x, original, description) {
    ref <- fread(original)
    check_columns(rounded_release(x), ref, description, c("QuerySet", "TargetSet"),
        exact = setdiff(names(ref), c("padj", "p_perm")), tolerance = 1e-12)
}
combined <- function(root, name) file.path(root, name, paste0(name, "_combined_results.csv"))
for (v in c("annotation", "live")) {
    for (stage_name in c("adult", "P12")) {
        x <- tables[stage == stage_name & panel %in% c("1C", "S1F") &
                    (geometry == v | mark == "DEG")]
        name <- if (stage_name == "adult") "HM_in_TAD_cmpt_fullpeak" else "P13_HM_in_cmpt_fullpeak"
        file <- if (v == "annotation") file.path(snap, paste0(stage_name, "_label_tests.csv")) else
            combined(today, name)
        id <- paste(stage_name, v, "compartment tests")
        checks[[id]] <- compare_family(x, file, id)
    }
    file <- if (v == "annotation") "../synthesis/hic/marks.csv" else combined(loop_folder, "HM_in_loops_labelshuffle")
    checks[[v]] <- compare_family(tables[panel == "2E" & geometry == v], file, paste(v, "loop selection"))
}
checks[["TAD"]] <- compare_family(tables[mark == "TAD"], combined(today, "TAD_in_cmpt"), "TAD to PC1")
checks[["DEG"]] <- compare_family(tables[panel == "2E" & mark == "DEG"], combined(loop_folder, "DEG_in_loops"), "DEG to loops")
checks[["anchors"]] <- compare_family(tables[mark == "anchors"], combined(loop_folder, "loop_in_cmpt"), "anchors to PC1")
# The last refresh retained all 18 non-mark rows. Check all displayed cells
# in the subsequent live version independently using the respective labels.
original <- fread(file.path(snap, "F2E.csv"))
new <- fread("../synthesis/hic/F2E.csv")
other <- grep("^(DEG|loops|anchors)_", new$query)
stopifnot(length(other) == 18L)
checks[["same18"]] <- check_columns(new[other], original[other], "unchanged 2E cells", c("query", "target"))
write_comparisons(checks, "31d_labels_and_widths.tsv")
