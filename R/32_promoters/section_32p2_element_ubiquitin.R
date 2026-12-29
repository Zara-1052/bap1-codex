# 32_promoters/section_32p2_element_ubiquitin.R
# Does one selected enhancer have different activity values depending on the target gene?
# Unit  an ABC element matched to the largest overlapping H2AK119ub peak
# Inputs  32o1 source and recovered ABC pairs plus the laboratory full-width DiffBind table
# Outputs  32_promoters/tables/abc/{activity.tsv,elements.tsv.gz,element_changes.tsv.gz}
# Working directory  research/R. Rscript 32_promoters/section_32p2_element_ubiquitin.R

suppressPackageStartupMessages({ library(data.table); library(GenomicRanges) })
source("shared/precision.R")
source("32_promoters/abc_pairs.R")
source("32_promoters/region_marks.R")
setDTthreads(1L)
out <- "32_promoters/tables/abc"
abc <- file.path(Sys.getenv("REPOS", "/data2/codex/repos"), "mariner_hi-c/abc")
peak_file <- file.path(abc, "K119ub_allATAC_diffbind_results_summit_appended_ap.txt")
source <- readRDS(file.path(out, "source.rds"))
fixed <- readRDS(file.path(out, "repaired.rds"))
key <- c("chr", "start", "end")
diffbind <- as.data.table(tsv_decimal(peak_file))
stopifnot(all(diffbind$Peak_End - diffbind$Peak_Start + 1L == diffbind$width))
peaks <- diffbind[, .(chrom = Peak_Chr, start = Peak_Start - 1L, end = Peak_End, Fold)]

# 32p2.1  Average link scores, preserving the first activity per element ---
# The old zero replacements made some activities depend on the target.
# Check all links within each genomic key before comparing with the mark.
by_element <- function(x) {
    index <- x[, .(wt = activity_base_WT[1], ko = activity_base_KO[1], n_genes = .N, category = class[1],
        variable = uniqueN(activity_base_WT) > 1L | uniqueN(activity_base_KO) > 1L), by = key]
    ids <- index[x, on = key, which = TRUE]
    order <- base::order(ids, method = "radix")
    sums <- group_totals(ids[order], as.matrix(x[order, .(delta_ABC, delta_unnorm)]), nrow(index))
    index[, c("mean_delta_abc", "mean_delta_unnorm") := .(sums[, 1] / n_genes, sums[, 2] / n_genes)]
    index[, delta_activity := ko - wt]
    cat(nrow(index), "elements,", sum(index$variable), "with variable activity across targets\n")
    index
}
old <- by_element(source)
correct <- by_element(fixed)
stopifnot(!any(correct$variable))

# 32p2.2  Resolve overlaps by width and then by the original peak row -------
# The earlier GRanges call omitted the BED +1 conversion. In half-open
# notation that extends the element one base to the left. The repaired BED
# version leaves its endpoints as supplied.
match_peak <- function(regions, historical) {
    x <- regions[, .(chrom = chr, start = start - as.integer(historical), end)]
    hits <- GenomicRanges::findOverlaps(as_bed_ranges(x), as_bed_ranges(peaks))
    i <- S4Vectors::queryHits(hits)
    j <- S4Vectors::subjectHits(hits)
    width <- pmin(x$end[i], peaks$end[j]) - pmax(x$start[i], peaks$start[j])
    overlap <- data.table(i, j, width)
    setorder(overlap, i, -width, j)
    chosen <- unique(overlap, by = "i")
    d <- regions[chosen$i]
    d[, Fold := peaks$Fold[chosen$j]]
    d[, peak := chosen$j - 1L]
    d
}
matched <- list(staged = match_peak(old, TRUE), restored = match_peak(correct, TRUE),
                restored_bed = match_peak(correct, FALSE))
saveRDS(matched, file.path(out, "element_versions.rds"))
write_precise(matched$restored_bed, file.path(out, "elements.tsv.gz"))
effect <- merge(matched$staged, matched$restored, by = key, all = TRUE, suffixes = c("_before", "_after"))
effect[, direction_changed := delta_activity_before * delta_activity_after < 0]
effect[, activity_changed := abs(delta_activity_before - delta_activity_after) >
                            1e-8 + 1e-5 * abs(delta_activity_after)]
bed <- matched$restored_bed[effect, on = key, which = TRUE]
effect[, peak_half_open := matched$restored_bed$peak[bed]]
print(effect[, .(n = .N, variable = sum(variable_before), changes = sum(activity_changed),
            reversed = sum(direction_changed), altered_peak = sum(peak_after != peak_half_open, na.rm = TRUE),
            missing_after_correction = sum(is.na(peak_half_open)))])
write_precise(effect, file.path(out, "element_changes.tsv.gz"))
statistics <- list()
for (input in names(matched)) {
    x <- matched[[input]]
    for (label in c("all", "nonpromoter")) {
        d <- if (label == "all") x else x[category != "promoter"]
        for (metric in c("delta_activity", "mean_delta_abc", "mean_delta_unnorm")) {
            statistics[[paste(input, label, metric)]] <- data.table(input, subset = label, predictor = metric,
                         n = nrow(d), peaks = uniqueN(d$peak), rho = cor(d[[metric]], d$Fold, method = "spearman"))
        }
    }
}
print(rbindlist(statistics))
write_precise(rbindlist(statistics), file.path(out, "activity.tsv"))
cat("Saved all three coordinate and activity versions in", out, "\n")
