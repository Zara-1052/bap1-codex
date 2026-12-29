# 31_panels/historical/section_31e_backgrounds.R
# Were the historical queries subsets of the regions used as their backgrounds?
# Unit  a differential interval, its overlaps with the nominated consensus, or a merged loop arm
# Inputs  original consensus and query BEDs, reconstructed 30i loops, 31b mask and targets
# Outputs  historical/{support,archive_labels,old_loop_effects}.tsv and historical/sets.rds
# Working directory  research/R. Rscript 31_panels/historical/section_31e_backgrounds.R
#
# Historical error. Intersecting a consensus peak does not make the query
# an identical member of the set that was permuted. See 31g for tested rows.
source("31_panels/panel_intervals.R")
source("31_panels/overlap_measures.R")
lab <- Sys.getenv("LAB_RS", "/data2/rs_256")
root <- file.path(lab, "workdir/overlap/runs")
pool_path <- file.path(root, "261101_HM_in_loops/beds")
compartment_path <- file.path(root, "261026_loops_diffhic3x3/beds")
folder <- "31_panels/historical"
regions <- readRDS("31_panels/tables/panel_regions.rds")
weights <- readRDS("31_panels/tables/chromosome_weights.rds")
mask <- regions$mask
marks <- c("K27ac", "K27me3", "K119ub", "ATAC")
prior <- fread("30_loops/tables/membership.tsv.gz")[rule == "historical"]
staged <- function(name, directory = pool_path) {
    unmasked(read_autosomes(file.path(directory, paste0(name, ".bed"))), mask)
}

# 31e.1  Recreate the old pools and target geometry --------------------------
# Historical domains were merged before masking. The four consensus groups
# were masked separately then pooled to define the mark placement space.
consensus <- setNames(lapply(paste0(marks, "_consensus"), staged), marks)
space <- merge_bed(rbindlist(consensus))
consensus$DEG <- regions$genes$adult[, ..bed_key]
arms <- unique_arms(prior, mask, mask_before_merge = FALSE)
consensus$loops <- unmasked(merge_bed(arms), mask)
loop_target <- lapply(arm_targets(arms), unmasked, mask = mask)
tad <- regions$tads
tad_target <- list(TAD_up = tad[up == TRUE], TAD_down = tad[down == TRUE],
                   TAD_invariant = tad[!up & !down])
domains <- regions$targets$adult$old
queries <- list()
for (mark in c(marks, "DEG")) {
    names <- paste0(mark, c("_up", "_down"))
    queries[[mark]] <- setNames(lapply(names, staged), names)
}
queries$loops <- loop_target
cat("Pooled autosomal intervals:", nrow(space), "total base pairs:", sum(space$end - space$start), "\n")
ub_gains <- queries$K119ub$K119ub_up
unmatched <- ub_gains[!hits(ub_gains, consensus$K119ub)]
print(head(unmatched))

# 31e.2  Count exact matches, missed queries and one-to-many overlaps ---------
support <- list()
for (mark in names(queries)) {
    u <- consensus[[mark]]
    for (name in names(queries[[mark]])) {
        query <- queries[[mark]][[name]]
        pairs <- findOverlaps(as_ranges(query), as_ranges(u))
        inside <- overlapsAny(as_ranges(query), as_ranges(space), type = "within")
        support[[name]] <- data.table(query = name, regions = nrow(query), universe = nrow(u),
            exact = sum(same_interval(query, u)), overlap = uniqueN(queryHits(pairs)),
            distinct_parents = uniqueN(subjectHits(pairs)), pairs = length(pairs), in_pool = sum(inside))
    }
}
support_table <- rbindlist(support)
print(support_table)
fwrite(support_table, file.path(folder, "support.tsv"), sep = "\t")
saveRDS(list(consensus = consensus, queries = queries, pool = space, tads = tad_target,
             loop_targets = loop_target, domains = domains), file.path(folder, "sets.rds"))

# 31e.3  Repeat the original RNG families, including hidden TAD cells ---------
# The old comparison used the size of the selected set but obtained the
# expected hit rate from the separate consensus intervals. Keep these rows
# as historical even when all Monte Carlo probabilities reproduce.
tests <- list()
for (mark in c(marks, "DEG")) {
    tests[[paste("1C", mark)]] <- cbind(panel = "1C", test_label_family(queries[[mark]],
        c(tad_target, domains), consensus[[mark]]))
}
tests[["1C TAD"]] <- cbind(panel = "1C", test_label_family(tad_target, domains, tad))
tests[["2E DEG"]] <- cbind(panel = "2E", test_label_family(queries$DEG, loop_target, consensus$DEG))
tests[["2E loops"]] <- cbind(panel = "2E", test_label_family(loop_target, domains, consensus$loops))
source_tests <- rbindlist(tests)
print(source_tests[QuerySet == "K119ub_up"])
fwrite(source_tests, file.path(folder, "archive_labels.tsv"), sep = "\t")

# 31e.4  Fix the unit while keeping the original domains ---------------------
# Every unmerged arm coordinate gets one row. Direction is a separate flag
# because the same anchor can contribute to more than one component.
distinct <- unmasked(arms, mask)
fixed <- list()
for (side in c("up", "down", "invariant")) for (target in names(domains)) {
    value <- panel_effect(distinct, distinct[[side]], hits(distinct, domains[[target]]),
                          weights, match_width = FALSE)
    fixed[[paste(side, target)]] <- cbind(data.table(query = paste0("loops_", side), target,
                                                     unit = "unique_anchor"), value)
}
fwrite(rbindlist(fixed), file.path(folder, "old_loop_effects.tsv"), sep = "\t")
cat("Saved old units and partial correction in", folder, "\n")
