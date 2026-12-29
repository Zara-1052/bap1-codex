# 33_compartments/section_33a_joint_pc1.R
# Where do control compartments switch from A at P13 to B in adults?
# Unit  a jointly measured 25 kb HOMER bin, with three replicates per cell
# Inputs  31b PC1, 32e masks and peaks, six control BEDs and ABC TSS windows
# Outputs  33_compartments/tables/{pc1_bins.rds,original_flip_bins.tsv.gz,
#          exact_signs.tsv.gz,unpaired_bins.tsv.gz}
# Working directory  research/R. Rscript 33_compartments/section_33a_joint_pc1.R

suppressPackageStartupMessages({ library(data.table); library(GenomicRanges) })
source("32_promoters/region_marks.R")
source("shared/precision.R")
setDTthreads(1L)
lab <- Sys.getenv("LAB_RS", "/data2/rs_256")
mariner <- file.path(Sys.getenv("REPOS", "/data2/codex/repos"), "mariner_hi-c")
folder <- file.path(lab, "workdir/Func_annotation_v2/subtracted_bedfiles/consensus")
promoters <- "32_promoters/tables"
out <- "33_compartments/tables"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
ages <- c("P13", "adult")
controls <- list(me3 = c("P12/P12_K27me3_ctrl.bed", "Epi/K27me3_ctrl.bed"),
                 ac = c("P12/P12_K27ac_ctrl.bed", "Epi/K27ac_ctrl.bed"),
                 ub = c("P12/P12_K119ub_ctrl.bed", "Epi/K119ub_ctrl_v3.bed"))
threshold <- .2

# 33a.1  Identify the common grid before testing the mark status ------------
linked_pc1 <- function(age) {
    table <- homer_samples(age)
    fields <- setdiff(names(table), bed_keys)
    setnames(table, fields, paste(age, fields, sep = "_"))
    table
}
p13 <- linked_pc1("P13")
adult <- linked_pc1("adult")
unpaired <- rbindlist(list(P13 = p13[!adult, on = bed_keys, ..bed_keys],
                           adult = adult[!p13, on = bed_keys, ..bed_keys]), idcol = "only_in")
print(unpaired[, .N, by = only_in])
fwrite(unpaired, file.path(out, "unpaired_bins.tsv.gz"), sep = "\t")
bins <- merge(p13, adult, by = bed_keys, sort = TRUE)
stopifnot(!anyNA(bins), !anyDuplicated(bins, by = bed_keys))
bins[, b100 := start %/% 100000L]
mask <- readRDS(file.path(promoters, "contact_mask.rds"))
bins[, clean := !overlaps_bed(bins, mask)]
bins[, block := paste(chrom, start %/% 5000000L, sep = "_")]
cat(nrow(bins), "shared bins,", sum(bins$clean), "unmasked\n")

# 33a.2  Distinguish marks at both ages from shared marked bases ------------
# A BED ending exactly at a bin edge has no bases in the next bin.
# The older test included that next bin. Keep both definitions explicit.
for (mark in names(controls)) {
    beds <- lapply(file.path(folder, controls[[mark]]), read_contact_bed)
    for (j in seq_along(ages)) {
        x <- beds[[j]]
        legacy <- overlaps_bed(bins, x[, .(chrom, start, end = end + 1L)])
        amount <- coverage_bp(bins, x)
        fields <- paste(ages[j], mark, c("original", "bp"), sep = "_")
        bins[, (fields) := .(legacy, amount)]
        cat(ages[j], mark, sum(legacy & amount == 0), "extra inclusive-end assignments\n")
    }
    shared <- GenomicRanges::intersect(as_bed_ranges(beds[[1]]), as_bed_ranges(beds[[2]]))
    spans <- data.table(chrom = as.character(seqnames(shared)), start = start(shared) - 1L, end = end(shared))
    bins[, (paste0(mark, "_shared_bp")) := coverage_bp(bins, spans)]
}
bins[, both_old := P13_me3_original & adult_me3_original]
bins[, both := P13_me3_bp > 0 & adult_me3_bp > 0]
bins[, never := P13_me3_bp == 0 & adult_me3_bp == 0]
bins[, shared := me3_shared_bp > 0]

# 33a.3  Preserve the two meanings of retaining compartment A --------------
# The study's "held" label tests a positive shift above 0.2. A positive
# mutant PC1 is a different criterion. Neither one requires the other.
bins[, flip := P13_ctrl > 0 & adult_ctrl < 0]
bins[, held := adult_change > threshold]
bins[, in_A := adult_mut > 0]
bins[, did := adult_change - P13_change]
tss <- fread(file.path(mariner, "abc/reference/mm10_tss.bed"))
setnames(tss, "#chr", "chrom")
bins[, ntss := contact_counts(bins, tss)]
print(bins[both_old & flip, .N, by = .(held, in_A)])

# 33a.4  Aggregate all clean peaks by summit rather than full-span overlap
# A missing mean here means no eligible peak. Leave it missing for later
# analyses that choose an explicit alternate or a missingness indicator.
for (stage in c("adult", "P12")) {
    for (mark in c("H2AK119ub", "H3K27me3", "H3K27ac")) {
        label <- paste(stage, mark, sep = "_")
        peaks <- readRDS(file.path(promoters, "peaks", paste0(label, ".rds")))
        eligible <- peaks[clean == TRUE, .(chrom, start = mid %/% 25000L * 25000L, Fold, Conc_ctrl)]
        # Sum in source peak order with compensation. Last-bit differences
        # can break ties in the downstream histogram tree predictor.
        values <- eligible[, .(n = .N), by = .(chrom, start)]
        group <- values[eligible, on = .(chrom, start), which = TRUE]
        index <- order(group, method = "radix")
        totals <- group_totals(group[index], as.matrix(eligible[index, .(Fold, Conc_ctrl)]), nrow(values))
        values[, `:=`(fold = totals[, 1] / n, ctrl = totals[, 2] / n)]
        position <- values[bins, on = .(chrom, start), which = TRUE]
        fields <- paste(label, c("fold", "ctrl", "n"), sep = "_")
        bins[, (fields) := values[position, .(fold, ctrl, n)]]
    }
}
saveRDS(bins, file.path(out, "pc1_bins.rds"))
write_precise(bins[both_old & flip], file.path(out, "original_flip_bins.tsv.gz"))

# 33a.5  Re-evaluate strict boundaries at the resolution of the source
# Three measurements in thousandths give an exact denominator of 3000.
# Compare integers at the threshold before redistributing tied values.
total_ticks <- function(stage, genotype) {
    fields <- paste0(stage, "_", genotype, "_M", 1:3)
    rowSums(round(1000 * as.matrix(bins[, ..fields])))
}
ticks <- data.table(bins[, ..bed_keys], early = total_ticks("P13", "ctrl"), adult = total_ticks("adult", "ctrl"),
                    early_mut = total_ticks("P13", "mut"), adult_mut = total_ticks("adult", "mut"))
ticks[, flip := early > 0L & adult < 0L]
ticks[, held := adult_mut - adult > round(3000 * threshold)]
ticks[, in_A := adult_mut > 0L]
exact <- cbind(ticks, original_flip = bins$flip, original_held = bins$held, original_in_A = bins$in_A)
print(exact[, .(flip_changed = sum(flip != original_flip), held_changed = sum(held != original_held),
                in_A_changed = sum(in_A != original_in_A))])
fwrite(exact, file.path(out, "exact_signs.tsv.gz"), sep = "\t")
cat("Saved PC1 replicates, inclusive and half-open overlaps, and threshold decisions in", out, "\n")
