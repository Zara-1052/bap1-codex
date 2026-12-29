# 30_loops/section_30b_candidates.R
# How often does the highest spatial resolution differ from the most significant earlier test?
# Unit  a pair of mm10 anchor starts within one age, possibly called at several resolutions
# Input  unmerged tested windows from 30a, or the laboratory's original per-resolution tables
# Outputs  30_loops/tables/*_candidates.tsv.gz and selections.tsv
# Working directory  research/R. Rscript 30_loops/section_30b_candidates.R

suppressPackageStartupMessages({
    library(data.table)
    library(GenomicRanges)
})
setDTthreads(1)
# Set to TRUE for a connected replay starting with the historical VC extraction in 30a.
use_vc_refits <- file.exists("30_loops/historical/vc_models.tsv.gz")
runs <- c(adult = "250402-late_outputs", P13 = "250831-early_outputs")
loop_root <- file.path(Sys.getenv("REPOS", "/data2/codex/repos"), "mariner_hi-c/loops/outputs")
radius <- 10000L
output <- "30_loops/tables"
dir.create(output, showWarnings = FALSE, recursive = TRUE)

# 30b.1  Start from candidate coordinates before the resolution was chosen ----
# low-count filtering has already occurred within each resolution. old_id
# alone is ambiguous because numbering starts again at each resolution.
if (use_vc_refits) {
    opportunities <- fread("30_loops/historical/vc_models.tsv.gz")
} else {
    read_candidates <- function(age, kb) {
        path <- file.path(loop_root, runs[[age]], sprintf("edgeR_results_res_%dkb", kb),
                          "primary_analysis/all_results_primary.tsv")
        d <- fread(path)
        d[, .(chr1, start1, end1, chr2, start2, end2, resolution = kb * 1000L,
              old_id = loop_id, age, old_q = FDR, old_p = PValue, old_fc = logFC)]
    }
    opportunities <- rbindlist(lapply(names(runs), function(age) {
        rbindlist(lapply(c(5L, 10L, 25L), function(kb) read_candidates(age, kb)))
    }))
}
cat("Using independently refit 5 by 5 statistics:", use_vc_refits, "\n")
print(opportunities[, .N, by = .(age, resolution)])
invalid <- opportunities[chr1 != chr2 | start1 %% resolution != 0 | start2 %% resolution != 0 |
                         end1 - start1 != resolution | end2 - start2 != resolution]
if (nrow(invalid)) { print(invalid[1]); stop("Off-grid anchors") }
stopifnot(!anyDuplicated(opportunities[, .(age, resolution, old_id)]),
          !anyNA(opportunities$old_q))

# 30b.2  Connect pairs only if BOTH ordered starts lie within 10 kb ------------
# Extend the first start by 10 kb on both sides, then check distance at the
# second start. Connected components allow chains even when their ends are far apart.
group_pairs <- function(d, distance) {
    starts <- GRanges(d$chr1, IRanges(start = d$start1 + 1L, width = 1L))
    neighbourhood <- resize(starts, 2L * distance + 1L, fix = "center")
    pairs <- findOverlaps(neighbourhood, starts)
    i <- queryHits(pairs)
    j <- subjectHits(pairs)
    near_both <- (i < j) & (abs(d$start2[i] - d$start2[j]) <= distance)
    g <- igraph::make_empty_graph(nrow(d), directed = FALSE)
    g <- igraph::add_edges(g, as.vector(rbind(i[near_both], j[near_both])))
    component <- igraph::components(g)$membership
    # Number by first appearance in input order, separately for each age.
    match(component, unique(component)) - 1L
}

# 30b.3  Choose one coordinate per component, retaining both versions ---------
# Finest uses width and coordinates alone. The old choice took the smallest
# adjusted P value in each component, breaking ties by first source row.
label_members <- function(d) {
    d <- d[, .(chr1, start1, end1, chr2, start2, end2, resolution, old_q, old_p, old_fc, old_id, age)]
    d[, cluster := group_pairs(d, radius)]
    d[, n := .N, by = cluster]
    d[, historical := seq_len(.N) == which.min(old_q), by = cluster]
    position_order <- order(d$resolution, d$start1, d$start2)
    d[, finest := FALSE]
    d[position_order[!duplicated(d$cluster[position_order])], finest := TRUE]
    stopifnot(sum(d$finest) == uniqueN(d$cluster), sum(d$historical) == sum(d$finest))
    d
}
adult <- label_members(opportunities[age == "adult"])
early <- label_members(opportunities[age == "P13"])
print(adult[cluster == adult[finest & !historical, cluster][1]])
selection <- rbind(adult, early)[, .(candidates = .N, components = sum(finest),
         by_old_q = sum(historical), unchanged = sum(historical & finest),
         singleton = sum(n == 1L), autosomal = sum(chr1 %in% paste0("chr", 1:19))),
         by = .(age, resolution)]
print(selection)
fwrite(adult, file.path(output, "adult_candidates.tsv.gz"), sep = "\t")
fwrite(early, file.path(output, "P13_candidates.tsv.gz"), sep = "\t")
fwrite(selection, file.path(output, "selections.tsv"), sep = "\t")
cat("Saved all windows, component IDs and choices under", output, "\n")
