# 37_nuclear/section_37m3_absolute_levels.R
# Could larger adult DNA modification in both sets come from different trajectories?
# Unit  one evoC pool in one genotype and age
# Inputs  37m2 timing libraries. Output  37_nuclear/tables/timing_absolute.tsv
# Working directory  research/R. Rscript 37_nuclear/section_37m3_absolute_levels.R

suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
source("37_nuclear/assay_design.R")
setDTthreads(1L)
out <- "37_nuclear/tables"
pools <- dna_pools()
fields <- c(earlier = "avg_low", later = "avg_high", later_minus_earlier = "contrast")
results <- list()
for (panel in c("lineage", "frank")) {
    profiles <- fread(file.path(out, paste0(panel, "_timing_libraries.tsv.gz")))
    selected <- profiles[regime == "ctrl8_0.15" & score == "timing" & stratified_by == "ctrl8" & method == "mean"]
    for (name in sort(unique(selected$mark))) {
        libraries <- selected[mark == name]
        libraries <- libraries[match(pools$sample_id, track)]
        stopifnot(identical(libraries$track, pools$sample_id), identical(libraries$condition, pools$condition),
                  identical(libraries$stage, pools$stage))
        for (history in names(fields)) {
            # 37m3.1  The cohorts are independent. Estimate adult minus P12
            # separately for control and mutant. The associated allocations
            # do not address confounding of age with processing series.
            y <- setNames(libraries[[fields[[history]]]], libraries$track)
            changes <- rbindlist(lapply(c("control", "mutant"), function(gt) {
                use <- libraries$condition == gt
                fit <- contrast_libraries(y[use], libraries$stage[use] == "adult")
                cbind(contrast = paste0(gt, "_dev"), fit)
            }))
            # 37m3.2  Estimate genotype within age with the sex/batch design.
            # The interaction subtracts the P12 effect from the adult effect.
            genotype <- dna_test(y, pools, by_batch = FALSE)
            setnames(genotype, "age", "contrast")
            n <- switch(history, earlier = libraries$n_low[1], later = libraries$n_high[1],
                        later_minus_earlier = libraries$n_high[1] + libraries$n_low[1])
            tag <- data.table(panel, history, metric = name, n)
            results[[length(results) + 1L]] <- cbind(tag, rbind(changes, genotype, use.names = TRUE))
        }
    }
}
effects <- rbindlist(results)
setnames(effects, c("wt", "mut"), c("reference", "comparison"))
print(effects[panel == "lineage" & metric == "core_sum", .(history, contrast, delta, lo, hi)])
write_precise(effects, file.path(out, "timing_absolute.tsv"))
cat("Saved all separate-stage and cross-age contrasts in", out, "\n")
