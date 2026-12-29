# 32_promoters/section_32g_promoter_context.R
# Could local promoter activity and overlapping chromatin explain the RNA changes?
# Unit  one autosomal ABC gene or one 5 kb contact bin, before contact weighting
# Inputs  32e masks and DiffBind, 32f genes, candidates and transcript positions, 31b PC1
# Outputs  32_promoters/tables/annotated_genes.rds, bins.rds
# Working directory  research/R. Rscript 32_promoters/section_32g_promoter_context.R

suppressPackageStartupMessages({ library(data.table); library(GenomicRanges) })
source("32_promoters/region_marks.R")
setDTthreads(1L)
out <- "32_promoters/tables"
lab <- Sys.getenv("LAB_RS", "/data2/rs_256")
mariner <- file.path(Sys.getenv("REPOS", "/data2/codex/repos"), "mariner_hi-c")
marks <- file.path(lab, "workdir/Func_annotation_v2/subtracted_bedfiles/consensus/Epi")
landmarks <- c(ctcf = file.path(mariner, "peaks/CTCF.bed"), k4me3 = file.path(marks, "K4me3_ctrl.bed"),
               k27ac = file.path(marks, "K27ac_ctrl.bed"), k27me3 = file.path(marks, "K27me3_ctrl.bed"))
genes <- readRDS(file.path(out, "genes.rds"))[chrom %in% autosomes]
elements <- readRDS(file.path(out, "elements.rds"))[chrom %in% autosomes]
mask <- readRDS(file.path(out, "contact_mask.rds"))
transcripts <- readRDS(file.path(out, "transcript_windows.rds"))
lengths <- fread(file.path(mariner, "peaks/mm10.chrom.sizes"), header = FALSE)
sizes <- setNames(lengths$V2, lengths$V1)

# 32g.1  Bin centers before any activity or RNA selection ------------------
# Keep the source's nominal 5 kb terminal bin even when a chromosome ends
# inside that bin. Annotation starts and ends remain half open.
bins <- rbindlist(lapply(autosomes, function(ch) {
    start <- seq.int(0L, sizes[ch] - 1L, by = 5000L)
    data.table(chrom = ch, start, end = start + 5000L, bin = start %/% 5000L)
}))
bins[, clean := !overlaps_bed(bins, mask)]
bins <- candidate_signal(bins, elements)
bins[, tss_free := !overlaps_bed(bins, transcripts)]
print(bins[, .(n = .N, clean = sum(clean), promoters = sum(prom_n), regulatory = sum(reg_n),
               strict = sum(strict_n), intergenic = sum(intergenic_n))])

# 32g.2  Count distinct neighbors before attaching their local activity -----
# A gene's own TSS is included in the initial overlap and then subtracted.
genes[, tss_shared := .N > 1L, by = .(chrom, tbin)]
genes[, coding_tss_shared := sum(gene_type == "protein_coding") > 1L, by = .(chrom, tbin)]
near <- genes[, .(chrom, start = tss - 50000L, end = tss + 50000L)]
starts <- genes[, .(chrom, start = tss, end = tss + 1L)]
genes[, adjacent_tss_count := contact_counts(near, starts) - 1L]
stopifnot(all(genes$adjacent_tss_count >= 0))
genes <- cbind(genes, local_activity(genes, elements))
print(genes[name == "Kirrel3", .(chrom, tss, name, local_n, local_act_wt, local_act_ko, adult_lfc)])

# 32g.3  Attach the containing 25 kb bin by chromosome and whole bin index
# Leave PC1 missing where HOMER supplied no usable compartment.
bins[, b25 := start %/% 25000L]
genes[, b25 := tss %/% 25000L]
for (age in c("P13", "adult")) {
    pc <- homer_samples(age)
    pc[, b25 := start %/% 25000L]
    stopifnot(!anyDuplicated(pc, by = c("chrom", "b25")))
    fields <- paste0(age, c("_pc_wt", "_pc_change"))
    for (table in list(bins, genes)) {
        index <- pc[table, on = .(chrom, b25), which = TRUE]
        table[, (fields) := .(pc$ctrl[index], pc$change[index])]
    }
}
print(genes[primary == TRUE, .(genes = .N, missing_P13 = sum(is.na(P13_pc_wt)), missing_adult = sum(is.na(adult_pc_wt)))])

# 32g.4  Promoter, gene body and contact bin are three different windows ---
# A peak touching more than one feature can contribute once to each.
promoters <- genes[, .(chrom, start = tss - 2500L, end = tss + 2500L)]
for (mark in names(landmarks)) {
    regions <- read_contact_bed(landmarks[[mark]])
    genes[, (paste0(mark, "_n")) := contact_counts(promoters, regions)]
    bins[, (paste0(mark, "_n")) := contact_counts(bins, regions)]
}
for (age in c("adult", "P12")) {
    assays <- c("H2AK119ub", "H3K27me3", "H3K27ac")
    if (age == "adult") assays <- c(assays, "ATAC", "Ring1B")
    for (mark in assays) {
        path <- file.path(out, "peaks", paste0(age, "_", mark, ".rds"))
        peaks <- readRDS(path)[clean == TRUE]
        at_start <- peak_summary(promoters, peaks, paste(age, "prom", mark, sep = "_"))
        over_gene <- peak_summary(genes, peaks, paste(age, "gene", mark, sep = "_"))
        genes <- cbind(genes, at_start, over_gene)
        if (age == "adult") bins <- cbind(bins, peak_summary(bins, peaks, paste(age, "bin", mark, sep = "_")))
        cat(age, mark, sum(at_start[[1]] > 0), "promoters with one or more peaks\n")
    }
}
stopifnot(!anyDuplicated(genes$name), !anyDuplicated(bins, by = c("chrom","bin")))
saveRDS(genes, file.path(out, "annotated_genes.rds"))
saveRDS(bins, file.path(out, "bins.rds"))
cat("Saved", nrow(genes), "autosomal genes and", nrow(bins), "bins in", out, "\n")
