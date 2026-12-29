# 31_panels/section_31h_full_peaks.R
# How much do full widths, repeated summits and absent workbook rows matter?
# Unit  tested peak, keeping one record per test even at coincident summits
# Inputs  31a workbook and complete DiffBind tests, 31b regions, 30i matched loop choices
# Outputs  tables/{peak_geometry,widths,full_effects,full_members,compared_with_cap}.tsv[.gz]
# Working directory  research/R. Rscript 31_panels/section_31h_full_peaks.R

source("31_panels/panel_intervals.R")
source("31_panels/overlap_measures.R")
folder <- "31_panels/tables"
books <- readRDS(file.path(folder, "paper_peaks.rds"))
tests <- readRDS(file.path(folder, "adult_tests.rds"))
regions <- readRDS(file.path(folder, "panel_regions.rds"))
weights <- readRDS(file.path(folder, "chromosome_weights.rds"))
membership <- fread("30_loops/tables/membership.tsv.gz")
early_cap <- fread(file.path(folder, "early_estimates.tsv"))
mask <- regions$mask
tads <- list(TAD_up = regions$tads[up == TRUE], TAD_down = regions$tads[down == TRUE])
historical <- unique_arms(membership[rule == "historical"], mask)
finest <- unique_arms(membership[rule == "finest"], mask)
adult_targets <- c(regions$targets$adult$by_bin, tads, arm_targets(historical))
early_targets <- regions$targets$P13$by_bin
fine_targets <- arm_targets(finest)

# 31h.1  Keep interval identity when the geometry changes --------------------
# A pair of distinct full peaks can share an annotation window and even
# have opposite signs. Do not join them on the shortened key.
atac <- books$adult$ATAC
duplicates <- atac[, .(records = .N, directions = uniqueN(sign)), by = .(seqnames, start, end)]
example <- duplicates[directions > 1][1]
print(atac[example, on = .(seqnames, start, end), .(Peak_Chr, Peak_Start, Peak_End, start, end, Fold, FDR)])
cat("ATAC annotations with conflicting labels", sum(duplicates$directions > 1), "\n")

# 31h.2  Compare all adult shapes with both versions of the tested set --------
# Every sign has its own comparison with the remaining rows. The capped
# definition chooses an internal summit or the midpoint for broad peaks.
measure_peak_set <- function(d, targets, mark, weights) {
    comparisons <- list()
    for (target in names(targets)) {
        flag <- hits(d, targets[[target]])
        for (side in c("up", "down")) {
            stat <- panel_effect(d, d[[side]], flag, weights, match_width = FALSE)
            comparisons[[paste(target, side)]] <- cbind(data.table(query = paste0(mark, "_", side), target), stat)
        }
    }
    tab <- rbindlist(comparisons)
    setnames(tab, c("comparison_hits", "comparison_n", "comparison_pct"),
                  c("other_hits", "others", "other_pct"))
    tab
}
geometries <- list()
for (mark in names(tests)) {
    for (source_name in c("paper", "all_tests")) {
        workbook <- source_name == "paper"
        x <- if (workbook) books$adult[[mark]] else tests[[mark]]
        choices <- if (workbook) c("cap", "full", "summit") else c("cap", "full")
        for (kind in choices) {
            d <- unmasked(peak_regions(x, kind), mask)
            repeated <- duplicated(d, by = bed_key) | duplicated(d, by = bed_key, fromLast = TRUE)
            value <- measure_peak_set(d, adult_targets, mark, weights)
            geometries[[paste(mark, source_name, kind)]] <- cbind(data.table(source = source_name, shape = kind,
                duplicated_geometry = sum(repeated)), value)
        }
    }
    cat("Calculated adult geometry variants for", mark, "\n")
}
geometry <- rbindlist(geometries)
fwrite(geometry, file.path(folder, "peak_geometry.tsv"), sep = "\t")

# 31h.3  Follow each full peak through all three comparisons -----------------
# P12 peaks map to P13 compartments. Adult peaks map to adult compartments,
# TADs and both historical and finest-position loop definitions.
widths <- members <- estimates <- list()
for (stage in c("P12", "adult")) for (mark in names(books[[stage]])) {
    input <- peak_regions(books[[stage]][[mark]], "full")
    d <- unmasked(input, mask)
    span <- d$end - d$start
    key <- paste(stage, mark)
    widths[[key]] <- data.table(stage, assay = mark, n = nrow(input), clean = nrow(d),
        above_10kb = sum(span > 10000), median = median(span), maximum = max(span))
    target_sets <- if (stage == "P12") list(early = early_targets) else
        list(paper = adult_targets, finest = fine_targets)
    d[, label := as.integer(up) - as.integer(down)]
    d[, assay := mark]
    d[, stage := stage]
    for (method in names(target_sets)) {
        groups <- target_sets[[method]]
        cell <- measure_peak_set(d, groups, mark, weights)
        cell[, panel := if (stage == "P12") "S1F" else fifelse(startsWith(target, "loops_"), "2E", "1C")]
        estimates[[paste(key, method)]] <- cbind(data.table(stage, rule = method), cell)
        for (group in names(groups)) d[, (paste0(method, "_", group)) := hits(d, groups[[group]])]
    }
    members[[key]] <- d
}
effects <- rbindlist(estimates)
cap <- rbind(geometry[source == "paper" & shape == "cap", .(query, target, cap_log2OR = log2OR)],
             early_cap[, .(query, target, cap_log2OR = log2OR)])
both <- merge(effects[rule != "finest"], cap, by = c("query", "target"))
stopifnot(nrow(both) == nrow(effects[rule != "finest"]))
print(both[, .(n = .N, sign_change = sum(log2OR * cap_log2OR < 0),
               max_difference = max(abs(log2OR - cap_log2OR))), by = panel])
fwrite(rbindlist(widths), file.path(folder, "widths.tsv"), sep = "\t")
fwrite(rbindlist(members, fill = TRUE), file.path(folder, "full_members.tsv.gz"), sep = "\t", na = "NA")
fwrite(effects, file.path(folder, "full_effects.tsv"), sep = "\t")
fwrite(both, file.path(folder, "compared_with_cap.tsv"), sep = "\t")
cat("Saved uncapped memberships, all adult geometries and full estimates under", folder, "\n")
