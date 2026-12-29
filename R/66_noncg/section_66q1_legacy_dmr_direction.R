# 66_noncg/section_66q1_legacy_dmr_direction.R
# Did the laboratory GST cross-tabulation label losses of gene-body 5mCG correctly?
# Unit  one tested GST interval, with the earlier one-per-symbol DMR annotation
# Inputs  all MeCP2 DiffBind rows and 06e's adult minimum-q 5mCG records
# Outputs  66_noncg/tables/legacy56/{dmr_assignments.rds,dmr_table.tsv,
#          dmr_change.tsv.gz,dmr_fisher.tsv}, figures/56e_dmr_direction.pdf
# Working directory  research/R. Rscript 66_noncg/section_66q1_legacy_dmr_direction.R

suppressPackageStartupMessages({ library(data.table); library(GenomicRanges); library(ggplot2) })
source("shared/precision.R")
setDTthreads(1L)
input <- file.path(Sys.getenv("REPOS", "/data2/codex/repos"), "mariner_hi-c/peaks/mecp2/MeCP2_annotated.txt")
gene_calls <- readRDS("06_reported_regions/historical/annotations/gene_calls.rds")
genes <- as.data.table(gene_calls$adult_mc)
out <- "66_noncg/tables/legacy56"
figures <- "66_noncg/figures"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
dir.create(figures, showWarnings = FALSE)
cutoff <- .05
peaks <- as.data.table(read.table(input, header = TRUE, sep = "\t", stringsAsFactors = FALSE, quote = "", fill = TRUE))
peaks[, `:=`(Chr = seqnames, Start = start, End = end, input_row = .I)]
peaks[, mecp2_class := fcase(FDR < cutoff & Fold > 0, "MeCP2 Up", FDR < cutoff & Fold < 0, "MeCP2 Down",
                              default = "Not Significant")]
stopifnot(all(peaks$End - peaks$Start + 1L == peaks$width), !anyDuplicated(genes$gene))

# 66q1.1  Test the scale independently of the column name ------------------
# The original program splits on zero. The two reported group means reveal
# that mod_fold_change is a ratio and therefore equals one at no change.
selected <- genes[is.finite(dmr_qvalue) & dmr_qvalue < cutoff]
selected[, ratio := mean_mod_group2 / mean_mod_group1]
selected[, delta := mean_mod_group2 - mean_mod_group1]
stopifnot(all(is.finite(selected$ratio)), all(abs(selected$ratio - selected$mod_fold_change) < 1e-12),
          max(abs(selected$delta - selected$mod_difference)) < 1e-12,
          all(sign(selected$ratio - 1) == sign(selected$mod_difference)))
print(selected[, .N, by = .(original = sign(mod_fold_change), corrected = sign(mod_difference))])
print(selected[mod_difference < 0][1, .(gene, chr, start, end, mean_mod_group1, mean_mod_group2,
                                         mod_fold_change, mod_difference)])
write_precise(selected, file.path(out, "dmr_measurements.tsv.gz"))

# 66q1.2  Change only the sign criterion in the first corrected comparison
# Preserve the original preference for a gain if a peak touches both
# directions. Also test the effect of converting the BED left edge.
ranges <- GRanges(peaks$Chr, IRanges(peaks$Start, peaks$End))
assign_overlap <- function(direction, shift = 0L, right_shift = 0L) {
    intervals <- GRanges(selected$chr, IRanges(selected$start + shift, selected$end + right_shift))
    links <- findOverlaps(ranges, intervals, ignore.strand = TRUE)
    i <- queryHits(links)
    j <- subjectHits(links)
    gain <- tabulate(i[direction[j] > 0], nrow(peaks))
    loss <- tabulate(i[direction[j] < 0], nrow(peaks))
    labels <- fcase(gain > 0, "Hyper-DMR", loss > 0, "Hypo-DMR", default = "No CG DMR")
    list(gain = gain, loss = loss, labels = labels,
         overlap = data.table(peak_row = i, gene_row = j, gene = selected$gene[j], sign = sign(direction[j])))
}
earlier <- assign_overlap(selected$mod_fold_change)
corrected <- assign_overlap(selected$mod_difference)
bed <- assign_overlap(selected$mod_difference, 1L)
# 06e also restores the last GTF base when the DMR end is zero-based
# inclusive. Keep that separate from treating the file as a standard BED.
gtf <- assign_overlap(selected$mod_difference, 1L, 1L)
summary <- peaks[, .(input_row, Chr, Start, End, Fold, FDR, mecp2_class)]
summary[, `:=`(original = earlier$labels, corrected = corrected$labels, bed = bed$labels, gtf = gtf$labels,
              gain_hits = corrected$gain, loss_hits = corrected$loss)]
summary[, both := gain_hits > 0 & loss_hits > 0]
print(summary[, .(n = .N, changed = sum(original != corrected), mixed = sum(both),
                   coordinate_only = sum(corrected != bed)), by = mecp2_class])
write_precise(summary[original != corrected | corrected != bed | corrected != gtf | both], file.path(out, "dmr_change.tsv.gz"))
saveRDS(list(peaks = peaks, genes = selected, summary = summary, original = earlier,
             corrected = corrected, bed = bed, gtf = gtf), file.path(out, "dmr_assignments.rds"))

# 66q1.3  Repeat the original Fisher comparison and count denominators ----
# The original 2-by-2 question only distinguishes any hit from no hit.
# The corrected 2-by-3 question also preserves direction. Peaks sharing
# gene bodies are dependent. These nominal tests are descriptive.
compare_classes <- function(label) {
    tab <- table(mecp2_class = summary$mecp2_class, dmr_overlap = summary[[label]])
    significant <- tab[c("MeCP2 Up","MeCP2 Down"), , drop = FALSE]
    any_hit <- cbind(overlap = rowSums(significant[, colnames(tab) != "No CG DMR", drop = FALSE]),
                     outside = significant[, "No CG DMR"])
    test <- fisher.test(significant, workspace = 2e7)
    binary <- fisher.test(any_hit)
    # Compare positive-DMR overlap against every other status. This
    # isolates the effect of assigning the ratio its correct null value.
    higher <- significant[, "Hyper-DMR"]
    higher_table <- cbind(higher, other = rowSums(significant) - higher)
    directional <- fisher.test(higher_table)
    rows <- as.data.table(as.data.frame(tab, stringsAsFactors = FALSE))
    setnames(rows, "Freq", "count")
    rows[, `:=`(total = sum(count), pct = 100 * count / sum(count)), by = mecp2_class]
    list(summary = rows, statistics = data.table(version = label, columns = ncol(significant), p = test$p.value,
                p_any_hit = binary$p.value, any_hit_odds_ratio = unname(binary$estimate),
                any_hit_low = binary$conf.int[1], any_hit_high = binary$conf.int[2],
                higher_odds_ratio = unname(directional$estimate), higher_low = directional$conf.int[1],
                higher_high = directional$conf.int[2], p_higher = directional$p.value))
}
comparisons <- setNames(lapply(c("original","corrected","bed","gtf"), compare_classes), c("original","corrected","bed","gtf"))
counts <- rbindlist(lapply(comparisons, "[[", "summary"), idcol = "version")
tests <- rbindlist(lapply(comparisons, "[[", "statistics"))
print(counts)
print(tests)
write_precise(counts, file.path(out, "dmr_table.tsv"))
write_precise(tests, file.path(out, "dmr_fisher.tsv"))

# 66q1.4  Keep the two panels side by side on the same scale --------------
# The plotted unit is a peak, including bins with more than one peak.
plotted <- counts[version %in% c("original","corrected") & mecp2_class != "Not Significant"]
plotted[, version := factor(version, levels = c("original","corrected"),
                           labels = c("Historical zero cutoff", "Corrected change direction"))]
plotted[, dmr_overlap := factor(dmr_overlap, levels = c("No CG DMR","Hypo-DMR","Hyper-DMR"))]
plot <- ggplot(plotted, aes(mecp2_class, count, fill = dmr_overlap)) +
       geom_col(position = position_dodge(.84), width = .77) +
       geom_text(aes(label = sprintf("%s\n%.1f%%", format(count,big.mark = ",",trim = TRUE), pct)),
                 position = position_dodge(.84), vjust = -.15, size = 3.3) +
       facet_wrap(~version) +
       scale_fill_manual(values = c("No CG DMR" = "#B8C4CD", "Hypo-DMR" = "#3278A7", "Hyper-DMR" = "#BC4F33"),
                    labels = c("No significant overlap","Lower 5mCG","Higher 5mCG")) +
       scale_y_continuous(expand = expansion(mult = c(0,.16))) +
       labs(title = "Which gene-body methylation changes overlap GST peaks?",
         subtitle = "One direction per GST interval. Gains keep their original priority when both directions overlap.",
         caption = "Up and down refer to GST in mutant. Percentages use the GST group as denominator.",
         x = NULL, y = "Tested GST intervals", fill = NULL) +
       theme_minimal(base_size = 11) + theme(legend.position = "bottom", panel.grid.major.x = element_blank(),
                 strip.text = element_text(face = "bold"), plot.title = element_text(face = "bold"))
ggsave(file.path(figures,"56e_dmr_direction.pdf"), plot, width = 10.5, height = 5.4, device = cairo_pdf)
cat("Saved interval assignments, all four tables and the two historical label comparisons in", out, "\n")
