# 33_compartments/section_33c1_fold_direction.R
# Does positive H3K27me3 Fold indicate a gain in the mutant?
# Unit  a tested autosomal peak and its 401 bp summit window
# Inputs  31a peak rows, 32e mask, four merged BigWigs and P12 sample counts
# Outputs  33_compartments/tables/direction_* and early_peak_counts.rds
# Working directory  research/R. Rscript 33_compartments/section_33c1_fold_direction.R

suppressPackageStartupMessages({ library(data.table); library(GenomicRanges); library(readxl) })
source("32_promoters/contact_intervals.R")
source("33_compartments/signal_runs.R")
source("shared/precision.R")
setDTthreads(1L)
lab <- Sys.getenv("LAB_RS", "/data2/rs_256")
tracks <- file.path(lab, "hic/ref_bigwigs")
workbooks <- file.path(lab, "hic/cool/cooltools/mark_saddle/diffbind_rep/fullpeak_diffbind")
count_file <- file.path(lab, "workdir/DPA/early/261031_P12_K27me3_fullpeak",
                        "261031_P12_K27me3_fullpeak_normalized_counts.csv")
out <- "33_compartments/tables"
mask <- readRDS("32_promoters/tables/contact_mask.rds")
marks <- readRDS("31_panels/tables/paper_peaks.rds")
age_names <- c(P13 = "P12", adult = "adult")
cutoff <- 0.05

# 33c1.1  Check the workbook labels, then use all autosomal tests ----------
# Early P12 ChIP-seq is paired to P13 Hi-C. These labels describe
# stages of development. The two assays were taken at different ages.
peak_windows <- function(age) {
    stage <- age_names[[age]]
    file <- file.path(workbooks, paste0(stage, "_H3K27me3_annotated.xlsx"))
    for (sheet in c("Output", "Upregulated", "Downregulated")) {
        raw <- as.data.table(read_xlsx(file, sheet = sheet, range = cell_cols("A:N")))
        stopifnot(!anyNA(raw[, .(Conc_mut, Conc_ctrl, Fold, FDR)]))
        if (sheet == "Upregulated") stopifnot(all(raw$Fold > 0))
        if (sheet == "Downregulated") stopifnot(all(raw$Fold < 0))
        cat(stage, sheet, nrow(raw), "rows before autosomal selection\n")
        if (sheet == "Output") print(raw[, .N, by = .(positive = Fold > 0, significant = FDR < cutoff)])
    }
    d <- marks[[stage]]$K27me3[, .(chrom = seqnames, start, end, Peak_Start, Peak_End,
                                    Conc_mut, Conc_ctrl, Fold, FDR, source_row)]
    d[, mid := (start + end) %/% 2L]
    # The manuscript placed this one-based midpoint directly on a BED grid.
    # Keep a corrected position and a mask that actually covers the first base.
    d[, `:=`(b25 = mid %/% 25000L * 25000L, b25_bed = (mid - 1L) %/% 25000L * 25000L,
             dconc = Conc_mut - Conc_ctrl, significance = fifelse(FDR < cutoff, "FDR<0.05", "other"),
             timepoint = age)]
    full <- d[, .(chrom, start = Peak_Start - 1L, end = Peak_End)]
    d[, clean := !overlaps_bed(full, mask)]
    d[, legacy_mask_clean := !overlaps_bed(full[, .(chrom, start = start + 1L, end)], mask)]
    d
}
early <- peak_windows("P13")
print(early[1])
adult <- peak_windows("adult")

# 33c1.2  Recount merged signal within each summit rather than the full peak
# The log concentration contrast and this local track contrast provide
# distinct checks. A local loss can occur inside a peak with a net gain.
summit_signal <- function(d, ctrl, mut) {
    windows <- d[, .(chrom, start = start - 1L, end)]
    stopifnot(all(windows$end - windows$start == 401L))
    control <- region_signal(windows, file.path(tracks, ctrl))
    mutant <- region_signal(windows, file.path(tracks, mut))
    d[, `:=`(bw_ctrl = control$signal, covered_ctrl = control$fraction,
             bw_mut = mutant$signal, covered_mut = mutant$fraction)]
    d[, dbw := bw_mut - bw_ctrl]
    d
}
early <- summit_signal(early, "P12_H3K27me3_ctrl.bw", "P12_H3K27me3_mut.bw")
adult <- summit_signal(adult, "H3K27me3Ctrl.bw", "H3K27me3Mut.bw")
peaks <- rbindlist(list(early, adult))
print(peaks[FDR < cutoff & sign(dbw) != sign(Fold), .N, by = timepoint])
saveRDS(peaks, file.path(out, "direction_peaks.rds"))
edges <- peaks[b25 != b25_bed | clean != legacy_mask_clean]
print(edges[, .(timepoint, chrom, Peak_Start, Peak_End, FDR, clean, legacy_mask_clean, b25, b25_bed)])
write_precise(edges, file.path(out, "direction_edge_cases.tsv"))

# 33c1.3  Count nonzero sign pairs separately from the rank correlation -----
# The rank comparison uses every retained peak, including ties at zero.
fold_checks <- function(d, subset_name) {
    rbindlist(lapply(c("dconc", "dbw"), function(field) {
        x <- d[[field]]
        take <- x != 0 & d$Fold != 0
        same <- sign(x[take]) == sign(d$Fold[take])
        data.table(timepoint = d$timepoint[1], subset = subset_name, measure = field,
                   n = nrow(d), nonzero = sum(take), spearman = cor(x, d$Fold, method = "spearman"),
                   same_sign = sum(same), fraction_same_sign = mean(same))
    }))
}
by_age <- split(peaks, peaks$timepoint)
standard <- rbindlist(lapply(by_age, function(d) {
    rbind(fold_checks(d, "all"), fold_checks(d[FDR < cutoff], "FDR<0.05"),
          fold_checks(d[FDR < cutoff & clean], "FDR<0.05,clean"))
}))
historical <- rbind(standard[subset != "FDR<0.05,clean"], rbindlist(lapply(by_age, function(d)
    fold_checks(d[FDR < cutoff & legacy_mask_clean], "FDR<0.05,clean"))))
print(standard)
write_precise(standard, file.path(out, "direction_checks.tsv"))
write_precise(historical, file.path(out, "direction_checks_legacy_mask.tsv"))

# 33c1.4  Return to four individual controls and four mutants at P12 --------
# One full-width interval must identify one count row. At each significant
# peak compare all sixteen cross-group pairs, with strict differences.
counts <- fread(count_file)
setnames(counts, c("seqnames", "start", "end"), c("chrom", "Peak_Start", "Peak_End"))
key_fields <- c("chrom", "Peak_Start", "Peak_End")
stopifnot(!anyDuplicated(counts, by = key_fields), !anyDuplicated(early, by = key_fields))
unmatched <- early[!counts, on = key_fields]
if (nrow(unmatched)) { print(unmatched[1]); stop("Missing P12 counts") }
joined <- counts[early, on = key_fields]
joined[, mean_ctrl := rowMeans(.SD), .SDcols = paste0("ctrl", 1:4)]
joined[, mean_mut := rowMeans(.SD), .SDcols = paste0("mut", 1:4)]
print(joined[, .(ctrl_error = max(abs(log2(mean_ctrl) - Conc_ctrl)),
                 mut_error = max(abs(log2(mean_mut) - Conc_mut)))])
selected <- joined[FDR < cutoff]
selected[, direction := fifelse(Fold > 0, "gain", "loss")]
print(selected[, .(n = .N, consistent = sum(sign(mean_mut - mean_ctrl) == sign(Fold))), by = direction])
selected[, all_pairs_agree := TRUE]
pairs <- list()
for (i in 1:4) for (j in 1:4) {
    difference <- selected[[paste0("mut", i)]] - selected[[paste0("ctrl", j)]]
    selected[, agrees := difference * sign(Fold) > 0]
    selected[, all_pairs_agree := all_pairs_agree & agrees]
    pairs[[paste(i, j)]] <- selected[, .(mut = i, ctrl = j, n = .N,
                       concordant = sum(agrees), fraction = mean(agrees)), by = direction]
}
selected[, agrees := NULL]
print(selected[, .(n = .N, all_16 = sum(all_pairs_agree)), by = direction])
saveRDS(list(all = joined, significant = selected), file.path(out, "early_peak_counts.rds"))
write_precise(rbindlist(pairs), file.path(out, "direction_P12_replicates.tsv"))
cat("Saved summit, mask and normalized sample checks in", out, "\n")
