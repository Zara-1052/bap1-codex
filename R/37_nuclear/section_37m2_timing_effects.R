# 37_nuclear/section_37m2_timing_effects.R
# How does Bap1 loss change DNA and chromatin at later versus earlier sites?
# Unit  a high-minus-low difference in a single lab library
# Inputs  37m1 assignments and the measured profiles from 41 and 42
# Outputs  37_nuclear/tables/{lineage,frank}_timing{,_libraries}.tsv.gz and _timing_all.rds
# Working directory  research/R. Rscript 37_nuclear/section_37m2_timing_effects.R

suppressPackageStartupMessages({ library(data.table); library(GenomicRanges) })
source("shared/precision.R")
source("37_nuclear/regulatory_sites.R")
source("37_nuclear/timing_comparisons.R")
setDTthreads(1L)
out <- "37_nuclear/tables"
panels <- c("lineage", "frank")
tracks <- nuclear_tracks()
pools <- dna_pools()
main <- "ctrl8_0.15"

for (label in panels) {
    panel <- developmental_panel(label, out, tracks)
    selected <- readRDS(file.path(out, paste0(label, "_timing_indices.rds")))
    # 37m2.1  Derive the core 5hmCG contrast in the first DNA pool ----------
    first <- selected[[paste(main, "timing", "ctrl8", sep = "/")]]
    high <- first$indices[first$group == 1L]
    low <- first$indices[first$group == -1L]
    y <- panel$dna$core_hmc
    cat(label, pools$sample_id[1], length(high), "later and", length(low), "earlier sites\n")
    print(panel$sites[head(high), .(chrom, center, source_index, d4, d8, d14)])
    cat("Center 5hmCG, later minus earlier in percentage points", mean(y[high, 1L]) - mean(y[low, 1L]), "\n")

    # 37m2.2  Fit effects of genotype on within-pool differences ------------
    # Each source site contributes equally to a DNA mean. The two chromatin
    # summaries distinguish a ratio of means from the typical-site change.
    summary <- rbindlist(lapply(selected, function(selection) {
        high <- selection$indices[selection$group == 1L]
        low <- selection$indices[selection$group == -1L]
        by_library <- group_libraries(panel$signal, panel$dna, high, low, tracks, pools)
        cbind(selection$tag, by_library)
    }))
    effects <- library_tests(summary, tracks, pools, names(first$tag))
    setnames(effects, "age", "stage")
    report <- effects[regime == main & score == "timing" & stratified_by == "ctrl8" &
                      mark %in% c("ac", "core_sum", "focal_hmc"), .(mark, stage, method, delta, lo, hi, p_perm)]
    print(report)
    saveRDS(summary, file.path(out, paste0(label, "_timing_all.rds")))
    write_precise(summary[regime == main], file.path(out, paste0(label, "_timing_libraries.tsv.gz")))
    write_precise(effects, file.path(out, paste0(label, "_timing.tsv.gz")))
    cat("Saved", nrow(effects), label, "contrasts in", out, "\n")
}
