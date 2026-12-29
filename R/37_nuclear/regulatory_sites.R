# 37_nuclear/regulatory_sites.R
# Relate independently measured developmental activity to Bap1 DNA and
# chromatin at the same set of genomic centers.
source("shared/intervals.R")
source("shared/quantile_bins.R")
source("37_nuclear/assay_design.R")

# Each retained row has common CpG support in both the center and flanks.
# The Frank and lineage panels have different distance definitions.
developmental_panel <- function(label, out, tracks) {
    directory <- switch(label, lineage = "42_lineage/tables", frank = "41_development/tables/frank")
    anchors <- readRDS(file.path(directory, "anchors.rds"))
    dna <- readRDS(file.path(directory, "paired_dna.rds"))
    near <- readRDS(file.path(directory, "near.rds"))
    public <- readRDS(file.path(out, "public_profiles.rds"))
    intervals <- public[panel == label]
    stopifnot(nrow(intervals) == nrow(anchors), nrow(anchors) == nrow(near),
              all(intervals$chrom == anchors$chrom), all(intervals$center == anchors$center),
              all(intervals$source_index == seq_len(nrow(anchors)) - 1L),
              all(near$index_anchor == intervals$source_index),
              all(intervals$start == anchors$center - 500L), all(intervals$end == anchors$center + 501L))
    if (label == "lineage") {
        distances <- fread(file.path(directory, "distance_check.tsv.gz"))
        stopifnot(all(distances$chrom == anchors$chrom), all(distances$center == anchors$center))
        valid <- distances$strict
        intervals[, c("ref_type", "frank_free") := .(anchors$ref_type, anchors$separate_frank)]
    } else {
        valid <- anchors$clean & anchors$distal
        intervals[, ac_frank := anchors$ac_class]
    }
    intervals[, c("nref", "ncg") := .(near$nref, near$ncg)]
    intervals[, etv_bound := overlaps_bed(intervals, fread(file.path(out, "etv_ac_loci.tsv.gz")))]
    intervals[, inside_enh := overlaps_bed(intervals, fread(file.path(out, "enh_loci.tsv.gz")))]
    intervals[, c("distal_eligible", "paired") := .(valid, dna$paired)]
    include <- which(valid & dna$paired)
    cat(label, length(include), "eligible centers of", nrow(intervals), "\n")
    signal <- as.matrix(near[include, tracks$track, drop = FALSE])
    stopifnot(all(is.finite(signal)), min(signal) >= -1e-5)
    signal[signal < 0] <- 0
    # Center and flanks use independent denominators in shared/spatial_totals.R.
    # The focal endpoint is center minus flank within each pool and mark.
    values <- list()
    zones <- c(core = "core", flank = "flank", focal = "core_minus_flank")
    for (zone in names(zones)) {
        x <- dna[[zones[[zone]]]]
        mc <- x$mc[include, , drop = FALSE]
        hmc <- x$hmc[include, , drop = FALSE]
        stopifnot(all(is.finite(mc)), all(is.finite(hmc)))
        values[[paste0(zone, "_mc")]] <- mc
        values[[paste0(zone, "_hmc")]] <- hmc
        values[[paste0(zone, "_sum")]] <- mc + hmc
    }
    list(sites = intervals[include], excluded = intervals[-include], signal = signal, dna = values)
}

# Day numbers count from labeling at P6. A higher timing score favors
# P20 over P10. Dependency scores subtract the perturbation from control.
developmental_scores <- function(x, offset) {
    fields <- c("d4", "d8", "d14", "etv", "brd", "wt_brd")
    y <- as.data.table(log2(as.matrix(x[, ..fields]) + offset))
    setnames(y, c("ctrl4", "ctrl8", "ctrl14", "KD_Etv1", "KD_Brd4", "P22_Brd4"))
    y[, timing := ctrl14 - ctrl4]
    y[, time1 := ctrl8 - ctrl4]
    y[, time2 := ctrl14 - ctrl8]
    y[, Etv1 := ctrl8 - KD_Etv1]
    y[, Brd4 := ctrl8 - KD_Brd4]
    y[, strength := (ctrl14 + ctrl4) / 2]
    y
}
# Split on deciles of one covariate or nested quintiles of two.
# Ties have average ranks and identical boundaries are combined.
timing_groups <- function(scores, endpoint, stratify) {
    g <- integer(nrow(scores))
    width <- if (length(stratify) == 1L) 10L else 5L
    for (label in stratify) {
        split <- data.table(bin = g, value = scores[[label]])
        cut <- split[, sub := quantile_bins(value, width) - 1L, by = bin]$sub
        stopifnot(!anyNA(cut))
        g <- g * width + cut
    }
    rank_table <- data.table(stratum = g, value = scores[[endpoint]])
    rank_table[, portion := rank(value, ties.method = "average") / .N, by = stratum]
    rank_table[, group := fifelse(portion <= .2, -1L, fifelse(portion > .8, 1L, 0L))]
    rank_table
}

# Return the alternative inclusion rules without using any Bap1 outcome.
timing_subsets <- function(d, label) {
    primary <- d$d8 >= .15
    sets <- list(ctrl8_0.07 = d$d8 >= .07, ctrl8_0.15 = primary, ctrl8_0.3 = d$d8 >= .30,
                 mean4_14 = (d$d4 + d$d14) / 2 >= .15,
                 outside_ED9c = primary & !d$etv_bound, outside_enh = primary & !d$inside_enh,
                 pc01 = primary, pc1 = primary)
    if (label == "lineage") {
        sets$separate_Frank <- primary & d$frank_free
        sets$GC_markers <- primary & !is.na(d$ref_type) & startsWith(d$ref_type, "GC_")
        sets$P14_mature <- primary & !is.na(d$ref_type) & d$ref_type == "GC_mature_P14"
        sets$P63_mature <- primary & !is.na(d$ref_type) & d$ref_type == "GC_mature_P63"
    } else sets$Frank_both <- primary & d$ac_frank == "Both"
    sets
}

# Attach rank labels by source index only after checking both coordinates.
fixed_timing <- function(panel, out, tracks) {
    measured <- developmental_panel(panel, out, tracks)
    d <- measured$sites
    groups <- readRDS(file.path(out, paste0(panel, "_timing_groups.rds")))
    chosen <- groups[score == "timing" & stratified_by == "ctrl8"]
    i <- match(d$source_index, chosen$source_index)
    active <- !is.na(i)
    stopifnot(!anyDuplicated(chosen$source_index), all(active == (d$d8 >= .15)),
              all(chosen$center[i[active]] == d$center[active]), all(chosen$chrom[i[active]] == d$chrom[active]))
    d[, time_group := chosen$group[i]]
    d[, mid_bin := chosen$stratum[i]]
    d[, timing := log2(d14 + .05) - log2(d4 + .05)]
    measured$sites <- d
    measured
}
