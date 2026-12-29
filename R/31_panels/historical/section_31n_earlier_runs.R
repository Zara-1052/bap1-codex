# 31_panels/historical/section_31n_earlier_runs.R
# Which comparisons preceded the December corrections to the peak sets?
# Unit  peak or merged arm under the older coordinate arithmetic
# Inputs  archived laboratory BEDs, current retained October and December runs
# Outputs  historical/{capped_inputs,october_labels,october_spatial,december_summits}.tsv[.gz]
# Working directory  research/R. Rscript 31_panels/historical/section_31n_earlier_runs.R
#
# These historical branches use the exact start numbers in the BEDs and
# allow nonidentical query and background regions. For corrected analyses
# use the tested-set and full-width comparisons.
source("31_panels/spatial.R")
source("31_panels/overlap_measures.R")
source("shared/precision.R")
lab <- Sys.getenv("LAB_RS", "/data2/rs_256")
root <- file.path(lab, "workdir/overlap/runs")
dpa <- file.path(lab, "workdir/Func_annotation_v2/subtracted_bedfiles/consensus")
mask <- readRDS("31_panels/tables/panel_regions.rds")$mask
out <- "31_panels/historical"
marks <- c(K27ac = "H3K27ac", K27me3 = "H3K27me3", K119ub = "H2AK119ub", ATAC = "ATAC")

# 31n.1  Rebuild the original capped and summit alternatives at each age -----
prepared <- list()
for (tp in c("adult", "P12", "dev")) {
    dir <- file.path(dpa, paste0(tp, "_DPA"), if (tp == "dev") "" else "fullpeak_summits")
    for (mark in if (tp == "adult") names(marks) else "K119ub") for (side in c("up", "down")) {
        base <- paste0(tp, "_", marks[[mark]])
        x <- read_autosomes(file.path(dir, paste0(base, "_fullpeak_", side, ".bed")))
        summit <- read_autosomes(file.path(dir, paste0(base, "_summit_", side, ".bed")))
        internal <- if (nrow(summit) == nrow(x)) {
            summit$chrom == x$chrom & summit$start >= x$start & summit$end <= x$end
        } else rep(FALSE, nrow(x))
        midpoint <- (x$start + x$end) %/% 2L
        if (any(internal)) midpoint[internal] <- (summit$start[internal] + summit$end[internal]) %/% 2L
        broad <- x$end - x$start > 10000L
        x[broad, `:=`(start = pmax(0, midpoint[broad] - 5000L), end = midpoint[broad] + 5000L)]
        short <- if (tp == "adult") mark else paste0(tp, "H2Aub")
        name <- paste0(short, "_", side)
        prepared[[name]] <- x
        prepared[[paste0(name, "_summit")]] <- summit
        if (tp == "adult" && mark == "K119ub") {
            prepared[[paste0("adultH2Aub_", side)]] <- x
            prepared[[paste0("adultH2Aub_", side, "_summit")]] <- summit
        }
    }
}
for (mk in names(marks)) {
    name <- paste0(mk, "_consensus")
    prepared[[name]] <- read_autosomes(file.path(dpa, "Epi", paste0(name, ".bed")))
}
staged <- rbindlist(prepared, idcol = "set")
setorder(staged, set, chrom, start, end)
print(staged[, .(rows = .N, max_width = max(end - start), bases = sum(end - start)), by = set])
fwrite(staged, file.path(out, "capped_inputs.tsv.gz"), sep = "\t")

# 31n.2  Recalculate the four October label-shuffle families ----------------
load_set <- function(name, run = "261026_loops_diffhic3x3") {
    x <- read_autosomes(file.path(root, run, "beds", paste0(name, ".bed")))
    if (run == "261206_TAD_chr1chr2_fix" && startsWith(name, "TAD")) return(x)
    unmasked(x, mask)
}
load_sets <- function(ids, run = "261026_loops_diffhic3x3") setNames(lapply(ids, load_set, run = run), ids)
compartment <- c("A_cmpt", "B_cmpt", "PC1_up", "PC1_down")
tad <- c("TAD_up", "TAD_down", "TAD_invariant")
loop <- c("loops_up", "loops_down", "loops_invariant")
groups <- list(Fig1_DEG_in_structure = list(c("DEG_up", "DEG_down"), c(compartment, tad, loop), "DEG_all"),
    Fig1_loop_in_cmpt = list(loop, compartment, "loops_all"),
    Fig1_loop_in_tad = list(loop, tad, "loops_all"),
    Fig1_P13_loop_in_cmpt = list(sub("loops_", "loops_P13_", loop), paste0(compartment, "_P13"), "loops_P13_all"))
results <- list()
for (run in names(groups)) {
    cfg <- groups[[run]]
    results[[run]] <- test_label_family(load_sets(cfg[[1]]), load_sets(cfg[[2]]), load_set(cfg[[3]]))
}
write_precise(rbindlist(results, idcol = "group"), file.path(out, "october_labels.tsv"))

# 31n.3  Reconstruct the older adult summit count and colour ----------------
# The source parallel simulation did not retain its worker states. Use the
# retained per-cell distribution moments to compare with analytic expectations.
space <- merge_bed(load_set("HM_space_consensus"))
previous <- fread(file.path(root, "261026_loops_diffhic3x3/Fig1_HM_in_loops/Fig1_HM_in_loops_combined_results.csv"))
spatial <- list()
for (mark in names(marks)) for (side in c("up", "down")) {
    q <- paste0(mark, "_", side)
    x <- load_set(q)
    expectation <- x$end - x$start
    for (t in loop) {
        y <- load_set(t)
        recorded <- previous[QuerySet == q & TargetSet == t]
        observed <- sum(hits(x, y))
        predicted <- sum(prefix_probability(space, y, expectation))
        comparison <- data.table(QuerySet = q, TargetSet = t, observed,
            log2OE_perm = round(log2(observed / recorded$mean_perm), 4L), predicted,
            mean_perm = recorded$mean_perm, sd_perm = recorded$sd_perm,
            mc_se = 100 * (recorded$mean_perm - predicted) / recorded$sd_perm,
            p_perm = recorded$p_perm)
        spatial[[paste(q, t)]] <- cbind(comparison, base_effect(space, x, y))
    }
}
terms <- rbindlist(spatial)
terms[, padj := p.adjust(p_perm, "BH")]
write_precise(terms, file.path(out, "october_spatial.tsv"))

# 31n.4  Hold the previous comparison population fixed, changing the query --
run <- "261206_TAD_chr1chr2_fix"
targets <- load_sets(c(tad, compartment), run)
summits <- list()
for (mk in names(marks)) {
    ids <- paste0(mk, c("_up", "_down"))
    queries <- setNames(lapply(paste0(ids, "_summit"), load_set, run = run), ids)
    summits[[mk]] <- test_label_family(queries, targets, load_set(paste0(mk, "_consensus"), run))
}
summits$DEG <- test_label_family(load_sets(c("DEG_up", "DEG_down"), run), targets, load_set("DEG_all", run))
write_precise(rbindlist(summits), file.path(out, "december_summits.tsv"))
cat("Saved capped inputs and earlier assay comparisons to", out, "\n")
