# 33_compartments/section_33c2_compartment_bins.R
# Which control compartment contains the net H3K27me3 gains?
# Unit  one 25 kb HOMER bin with at least one significant peak
# Inputs  33c1 peak measurements, 31b PC1, 32e mask, TSS and control K27ac
# Outputs  33_compartments/tables/{pc1_orientation,direction_bins,
#          direction_summary,direction_coordinate_sensitivity}.tsv and bin_links.rds
# Working directory  research/R. Rscript 33_compartments/section_33c2_compartment_bins.R

suppressPackageStartupMessages({ library(data.table); library(GenomicRanges) })
source("32_promoters/contact_intervals.R")
source("shared/precision.R")
setDTthreads(1L)
lab <- Sys.getenv("LAB_RS", "/data2/rs_256")
repos <- Sys.getenv("REPOS", "/data2/codex/repos")
consensus <- file.path(lab, "workdir/Func_annotation_v2/subtracted_bedfiles/consensus")
ac_files <- c(P13 = "P12/P12_K27ac_ctrl.bed", adult = "Epi/K27ac_ctrl.bed")
tss <- fread(file.path(repos, "mariner_hi-c/abc/reference/mm10_tss.bed"))
setnames(tss, "#chr", "chrom")
out <- "33_compartments/tables"
mask <- readRDS("32_promoters/tables/contact_mask.rds")
peaks <- readRDS(file.path(out, "direction_peaks.rds"))
ages <- c("P13", "adult")
samples <- c(paste0("ctrl_M", 1:3), paste0("mut_M", 1:3))
cutoff <- .05

# 33c2.1  Test the orientation of each library's PC1 on each chromosome -----
# If positive PC1 denotes an active compartment, we expect higher values in
# bins containing control acetylation peaks and annotated start sites.
orientation <- function(age, d, annotation, name) {
    density <- contact_counts(d, annotation)
    d <- copy(d)
    d[, count := density]
    rbindlist(lapply(samples, function(id) {
        d[, {
            x <- get(id)
            list(timepoint = age, sample = id, reference = name, n_bins = .N,
                 spearman = cor(x, count, method = "spearman"),
                 median_diff = median(x[count > 0]) - median(x[count == 0]))
        }, by = chrom]
    }))
}
pc <- setNames(lapply(ages, homer_samples), ages)
checks <- rbindlist(lapply(ages, function(age) {
    unmasked <- pc[[age]][!overlaps_bed(pc[[age]], mask)]
    ac <- read_contact_bed(file.path(consensus, ac_files[[age]]))
    rbind(orientation(age, unmasked, ac, "control K27ac"),
          orientation(age, unmasked, tss, "gene TSS"))
}))
print(checks[, .(n = .N, min = min(spearman), max = max(spearman)), by = .(timepoint, reference)])
print(checks[spearman <= 0])
write_precise(checks, file.path(out, "pc1_orientation.tsv"))

# 33c2.2  Join each significant summit to one PC1 bin at the matched age ----
# Marking a peak as clean and excluding an entire masked bin are distinct
# operations. The plotted population uses all hits before either filter.
lookup <- rbindlist(pc, idcol = "timepoint")[, .(timepoint, chrom, bin = start, PC1_ctrl = ctrl)]
stopifnot(!anyDuplicated(lookup, by = c("timepoint", "chrom", "bin")))
summit_links <- function(position) {
    hits <- peaks[FDR < cutoff]
    hits[, bin := get(position)]
    hits[, PC1_ctrl := lookup[hits, on = .(timepoint, chrom, bin), PC1_ctrl]]
    cat(position, nrow(hits), "significant peaks,", sum(is.na(hits$PC1_ctrl)), "without PC1\n")
    hits
}
original <- summit_links("b25")
converted <- summit_links("b25_bed")
print(original[bin != converted$bin, .(timepoint, chrom, source_row, b25, b25_bed, Fold, PC1_ctrl)])
saveRDS(list(b25 = original, b25_bed = converted), file.path(out, "bin_links.rds"))

# 33c2.3  Average significant peaks within bin before assigning direction ---
# Fold > 0 means a gain, supported by the concentrations and sample counts
# in 33c1. The earlier manuscript called Fold < 0 a gain. Reproduce that
# rule separately so that correcting the label cannot change any selection.
collapse_bins <- function(d) {
    x <- d[!is.na(PC1_ctrl), .(Fold = mean(Fold), FDR = min(FDR), PC1_ctrl = PC1_ctrl[1],
              n_peaks = .N, min_fold = min(Fold), max_fold = max(Fold)),
              by = .(timepoint, chrom, start = bin)]
    x[, end := start + 25000L]
    x[, mixed := min_fold < 0 & max_fold > 0]
    x[, clean := !overlaps_bed(x, mask)]
    if (any(x$Fold == 0)) { print(x[Fold == 0][1]); stop("Unresolved zero mean") }
    x[, corrected_direction := fifelse(Fold > 0, "gain", "loss")]
    x[, source_direction := fifelse(Fold < 0, "up", "down")]
    x[, revised_direction := fifelse(Fold > 0, "up", "down")]
    x[order(timepoint, chrom, start)]
}
displayed <- collapse_bins(original)
bed <- collapse_bins(converted)
write_precise(displayed, file.path(out, "direction_bins.tsv"))
write_precise(bed, file.path(out, "direction_bins_bed.tsv"))
both <- rbindlist(list(b25 = displayed, b25_bed = bed), idcol = "coordinate")
sensitivity <- both[, .(bins = .N, n_positive = sum(PC1_ctrl > 0), median = median(PC1_ctrl)),
                   by = .(age = timepoint, coordinate, direction = corrected_direction)]
print(sensitivity)
write_precise(sensitivity, file.path(out, "direction_coordinate_sensitivity.tsv"))

# 33c2.4  Compare the entire figure with a masked, nonmixed subset ----------
# The denominator is the number of distinct bins in each direction.
populations <- rbindlist(list(exact_source = displayed, clean_nonmixed = displayed[clean & !mixed]),
                         idcol = "population")
summary_bins <- populations[, .(n_bins = .N, n_peaks = sum(n_peaks), n_mixed = sum(mixed),
           n_positive_PC1 = sum(PC1_ctrl > 0), positive_fraction = mean(PC1_ctrl > 0),
           median_PC1 = median(PC1_ctrl), q25_PC1 = quantile(PC1_ctrl, .25), q75_PC1 = quantile(PC1_ctrl, .75)),
           by = .(timepoint, population, corrected_direction, source_direction, revised_direction)]
print(summary_bins)
write_precise(summary_bins, file.path(out, "direction_summary.tsv"))
cat("Saved the historical and revised side assignments and the BED sensitivity in", out, "\n")
