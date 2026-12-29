# 31_panels/historical/section_31o_replaced_domains.R
# How much changes when the October TAD targets are replaced?
# Unit  one RNA or loop class compared with one structural category
# Inputs  31n restaged BED recount, 31b whole TADs, old TAD counts, staging manifest
# Outputs  historical/october_{tad_sources,from_counts,whole_domains,tad_changes}.tsv
# Working directory  research/R. Rscript 31_panels/historical/section_31o_replaced_domains.R
#
# Historical error. The earlier TAD files were deleted and replaced in place.
# Their original coordinates have not been recovered. The old counts are
# supplied for a downstream null replay only. The independent recount in
# 31n and the new whole-domain calculation below use no archived hit counts.

source("31_panels/panel_intervals.R")
source("31_panels/overlap_measures.R")
source("shared/precision.R")
lab <- Sys.getenv("LAB_RS", "/data2/rs_256")
root <- file.path(lab, "workdir/overlap/runs")
folder <- file.path(root, "261026_loops_diffhic3x3")
manifest <- fread(file.path(root, "260720_Fig1_HM_in_structure/MANIFEST_beds.tsv"))
out <- "31_panels/historical"
recount <- fread(file.path(out, "october_labels.tsv"))
regions <- readRDS("31_panels/tables/panel_regions.rds")
mask <- regions$mask
domains <- regions$tads
tad_names <- c("TAD_up", "TAD_down", "TAD_invariant")
seed <- 42L

# 31o.1  Removing two chromosomes from today's TAD table is insufficient -----
# The July manifest records a different number of intervals and bases even
# after this restriction. The original TAD_all had also merged domains.
tad_sets <- list(TAD_up = domains[up == TRUE, ..bed_key], TAD_down = domains[down == TRUE, ..bed_key],
                 TAD_invariant = domains[!up & !down, ..bed_key], TAD_all = domains[, ..bed_key])
source_sizes <- list()
for (key in names(tad_sets)) {
    d <- tad_sets[[key]]
    prior <- d[!(chrom %in% c("chr1", "chr2"))]
    if (key == "TAD_all") prior <- merge_bed(prior)
    initial <- manifest[set == key]
    source_sizes[[key]] <- data.table(set = key, archived_n = initial$n, archived_bp = initial$bp,
        without_chr1chr2 = nrow(prior), without_chr1chr2_bp = sum(prior$end - prior$start),
        current_n = nrow(d), current_bp = sum(d$end - d$start))
}
print(rbindlist(source_sizes))
fwrite(rbindlist(source_sizes), file.path(out, "october_tad_sources.tsv"), sep = "\t")

# 31o.2  Replay the family from observed counts, preserving draw order -------
# A replacement changes both the number of target hits and the simulated
# stream used by subsequent cells. BH adjustment spans the entire family.
all_families <- whole_families <- list()
for (name in unique(recount$group)) {
    present <- recount[group == name]
    input <- copy(present[, .(QuerySet, TargetSet, n_query, n_universe, n_target_in_universe, observed)])
    target_rows <- which(input$TargetSet %in% tad_names)
    if (length(target_rows)) {
        path <- file.path(folder, name, paste0(name, "_combined_results.csv"))
        previous <- fread(path, select = c("QuerySet", "TargetSet", "n_target_in_universe", "observed"))
        previous <- previous[input[target_rows], on = .(QuerySet, TargetSet), which = TRUE]
        stopifnot(!anyNA(previous), !anyDuplicated(previous))
        recorded <- fread(path, select = c("n_target_in_universe", "observed"))[previous]
        input[target_rows, c("n_target_in_universe", "observed") := recorded]
    }
    set.seed(seed)
    effects <- rbindlist(lapply(seq_len(nrow(input)), function(i) {
        label_test(input$n_query[i], input$observed[i], input$n_universe[i], input$n_target_in_universe[i])
    }))
    effects[, padj := p.adjust(p_perm, "BH")]
    effects[, exact_adj := p.adjust(exact_p, "BH")]
    all_families[[name]] <- cbind(input[, .(QuerySet, TargetSet, supplied = TargetSet %in% tad_names)], effects)
}
original <- rbindlist(all_families, idcol = "group")
write_precise(original, file.path(out, "october_from_counts.tsv"))

# 31o.3  Recompute RNA and loop overlaps with all 4,709 whole domains -------
# Keep the original masked queries, comparison population and target order.
# This isolates the domain correction. It does not repair the independent
# issue of merged loop anchors in the historical label-shuffle population.
read_masked <- function(id) {
    path <- file.path(folder, "beds", paste0(id, ".bed"))
    unmasked(read_autosomes(path), mask)
}
for (name in unique(recount$group)) {
    current <- recount[group == name]
    if (!any(current$TargetSet %in% tad_names)) {
        whole_families[[name]] <- current[, !"group"]
        next
    }
    queries <- unique(current$QuerySet)
    targets <- unique(current$TargetSet)
    universe <- if (name == "Fig1_DEG_in_structure") "DEG_all" else "loops_all"
    query <- setNames(lapply(queries, read_masked), queries)
    target <- setNames(lapply(targets, function(key) {
        if (key %in% tad_names) tad_sets[[key]] else read_masked(key)
    }), targets)
    whole_families[[name]] <- test_label_family(query, target, read_masked(universe))
}
whole <- rbindlist(whole_families, idcol = "group", use.names = TRUE)
write_precise(whole, file.path(out, "october_whole_domains.tsv"))
keys <- c("group", "QuerySet", "TargetSet")
stopifnot(identical(whole[, ..keys], original[, ..keys]), identical(whole[, ..keys], recount[, ..keys]))
changes <- original[, .(group, QuerySet, TargetSet, supplied, original_hits = observed,
    original_target = n_target_in_universe, original_log2OR = log2OR, original_z = z,
    original_p = p_perm, original_q = padj, original_direction = direction)]
for (source in c("restaged", "whole")) {
    revised <- if (source == "whole") whole else recount
    columns <- c("observed", "n_target_in_universe", "log2OR", "z", "p_perm", "padj", "direction")
    labels <- c("hits", "target", "log2OR", "z", "p", "q", "direction")
    for (j in seq_along(columns)) {
        set(changes, j = paste(source, labels[j], sep = "_"), value = revised[[columns[j]]])
    }
}
changes[, direction_changed := original_direction != whole_direction]
changes[, decision_changed := (original_q < .05) != (whole_q < .05)]
print(changes[, .(cells = .N, changed_hits = sum(original_hits != whole_hits),
    changed_direction = sum(direction_changed), changed_q_call = sum(decision_changed)), by = group])
print(changes[direction_changed | decision_changed])
write_precise(changes, file.path(out, "october_tad_changes.tsv"))
cat("Saved supplied-count and independently recomputed domain contrasts in", out, "\n")
