# 31_panels/section_31i_placements.R
# Where could a peak of the observed width have been placed under each null?
# Unit  a query interval, or a clipped fragment for comparisons between ages
# Inputs  November 1 differential and consensus BEDs, the 31b mask, 31c draws
# Outputs  tables/spatial_geometry.tsv and spatial_loops.tsv
# Working directory  research/R. Rscript 31_panels/section_31i_placements.R
source("31_panels/spatial.R")
source("31_panels/overlap_measures.R")
root <- file.path(Sys.getenv("LAB_RS", "/data2/rs_256"), "workdir/overlap/runs")
output <- "31_panels/tables"
mask <- readRDS(file.path(output, "panel_regions.rds"))$mask
weights <- readRDS(file.path(output, "chromosome_weights.rds"))
studies <- c("loops", "crosswise", "K27ac", "K27me3")
modes <- c("fullpeak", "summit")

# 31i.1  Follow the H3K27ac gains in the old loop comparison ----------------
# The intended footprint is the union of all four marks. Inspect any query
# extending beyond it before restricting the corrected comparison.
inputs <- spatial_inputs("loops", "fullpeak", root, mask)
acetylation <- inputs$queries$K27ac_up
pooled <- inputs$spaces$K27ac_up
strengthened <- inputs$targets$loops_up
supported <- overlapsAny(as_ranges(acetylation), as_ranges(pooled), type = "within")
widths <- acetylation$end - acetylation$start
print(acetylation[!supported][1])
cat("Gains touching a strengthened loop:", sum(hits(acetylation, strengthened)),
    "of", nrow(acetylation), "before the footprint restriction\n")
cat("Expected under chromosome prefixes:", sum(prefix_probability(pooled, strengthened, widths)), "\n")
cat("Expected at legal starts:", sum(legal_probability(pooled, strengthened, widths[supported])),
    "among", sum(supported), "supported peaks\n")

# 31i.2  Repeat for every target, geometry and footprint ----------------------
# The corrected experiment preserves the widths of supported queries. Count
# an observed interval just once even if several target intervals touch it.
records <- list()
dir.create(file.path(output, "geometry"), showWarnings = FALSE)
for (mode in modes) for (study in studies) {
    inputs <- spatial_inputs(study, mode, root, mask)
    for (name in names(inputs$queries)) {
        query <- inputs$queries[[name]]
        space <- inputs$spaces[[name]]
        inside <- overlapsAny(as_ranges(query), as_ranges(space), type = "within")
        w <- query$end - query$start
        supported_query <- query[inside]
        for (target_name in names(inputs$targets)) {
            target <- inputs$targets[[target_name]]
            observed <- hits(query, target)
            prefix <- prefix_probability(space, target, w)
            intended <- legal_probability(space, target, w[inside])
            chr <- by_autosome(cbind(observed[inside], intended), supported_query$chrom)
            resampled <- weights %*% chr
            interval <- quantile(log2(resampled[, 1] / resampled[, 2]), c(.025, .975),
                                 na.rm = TRUE, names = FALSE, type = 7)
            records[[paste(study, mode, name, target_name)]] <- cbind(data.table(
                study, mode, query = name, target = target_name, archived_n = length(w),
                archived_hits = sum(observed), prefix_mean = sum(prefix),
                supported_n = sum(inside), supported_hits = sum(observed[inside]), legal_mean = sum(intended),
                log2OE = log2(sum(observed[inside]) / sum(intended)), low = interval[1], high = interval[2]),
                base_effect(space, query, target))
        }
    }
    partial <- rbindlist(records)
    group <- paste(study, mode, sep = "_")
    fwrite(partial[paste(partial$study, partial$mode, sep = "_") == group],
           file.path(output, "geometry", paste0(group, ".tsv")), sep = "\t", na = "NA")
    cat(study, mode, "completed\n")
}
spatial <- rbindlist(records)
spatial[, sign_change := sign(archived_hits - prefix_mean) != sign(supported_hits - legal_mean)]
print(spatial[, .(cells = .N, sign_changes = sum(sign_change)), by = .(study, mode)])
fwrite(spatial, file.path(output, "spatial_geometry.tsv"), sep = "\t", na = "NA")
fwrite(spatial[study == "loops" & mode == "fullpeak"], file.path(output, "spatial_loops.tsv"), sep = "\t")
cat("Saved the two spatial nulls and original base-pair odds under", output, "\n")
