# 37_nuclear/section_37b_reference_regions.R
# Do Bap1-responsive regions coincide with independently defined nuclear neighborhoods?
# Unit  one mm10 interval in a workbook or the lab domain BED
# Inputs  Zhao source workbooks, Scrutton Alvarado Table S1 and lab enhancer domains
# Outputs  37_nuclear/tables/{enh,gene,ac,etv_ac,hgd,lab}_loci.tsv.gz, merged spans and overlaps
# Working directory  research/R. Rscript 37_nuclear/section_37b_reference_regions.R

suppressPackageStartupMessages({
    library(data.table)
    library(readxl)
    library(GenomicRanges)
})
setDTthreads(1L)
source("shared/precision.R")
source("37_nuclear/reference_regions.R")
root <- Sys.getenv("NUCLEAR_SOURCES", "/data2/codex/work/downloads/nuclear")
out <- "37_nuclear/tables"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
sheets <- file.path(root, sprintf("41556_2026_2043_MOESM%d_ESM.xlsx", 3:5))
hgd_file <- file.path(root, "biolopen-14-062005-TableS1.xlsx")
lab_file <- file.path(Sys.getenv("MEGAENHANCER_RESULTS",
                       "/data2/rs_256/hic/cool/exploratory/megaenhancer_report/results"), "enh_domains_mega.bed")
files <- data.table(path = c(sheets, hgd_file, lab_file))
files[, sha256 := vapply(path, function(f) digest::digest(file = f, algo = "sha256"), "")]
stopifnot(files$sha256[5] == "1873006e84619973b75b618b5e0b9706a977a1fc22cdbf1c05215c8a33272b31")
fwrite(files, file.path(out, "panel_inputs.tsv"), sep = "\t")

# 37b.1  Follow one region from its plotted location to its Etv1 group ------
# P6 and P22 are tissue ages. Day 8 after P6 labeling corresponds to P14.
enh <- contact_windows(sheets[2], "enh", "Fig. 4e", 105000L)
gene <- contact_windows(sheets[3], "gene", "Extended Data Fig. 7e", 100000L)
print(enh[1])

# Figure 5j supplies scores, without coordinates. Match its day 8 controls
# across panels. Inspect the nearest alternative score for every assignment.
heads <- read_xlsx(sheets[2], sheet = "Fig. 5j", range = "A3:L4", col_names = FALSE,
                  col_types = "text", .name_repair = "unique_quiet")
stopifnot(all(unlist(heads[1, c(1, 5, 9)]) == c("Etv1KD DN (str)", "Etv1KD DN (weak)", "NC")),
          all(unlist(heads[2, ]) == rep(c("d8 ctrl", "d8 KD", "d14 ctrl", "d14 KD"), 3)))
scores <- as.data.table(read_xlsx(sheets[2], sheet = "Fig. 5j", skip = 4L, col_names = FALSE,
                                   .name_repair = "unique_quiet"))
extract_group <- function(first, label) {
    fields <- first + 0:3
    x <- scores[, ..fields]
    setnames(x, c("d8_ctrl5j", "d8_KD", "d14_ctrl5j", "d14_KD"))
    x[, row5j := .I + 4L]
    x <- x[rowSums(is.na(x[, 1:4])) < 4L]
    stopifnot(!anyNA(x))
    x[, group := label]
    x[, d14_log2KD := log2(d14_KD / d14_ctrl5j)]
    x[, d8_log2KD := log2(d8_KD / d8_ctrl5j)]
    x
}
kd <- rbind(extract_group(1L, "strong"), extract_group(5L, "weak"), extract_group(9L, "NC"))
difference <- abs(outer(enh$d8, kd$d8_ctrl5j, "-"))
closest <- max.col(-difference, ties.method = "first")
enh <- cbind(enh, kd[closest])
enh[, d8_error := difference[cbind(.I, closest)]]
enh[, alternative_gap := apply(difference, 1L, function(x) sort(x, partial = 2L)[2L])]
enh[, d14_difference := d14_ctrl5j - d14]
bad <- enh[d8_error >= 5.1e-10 | alternative_gap <= 1e-7 | duplicated(closest) |
           group != fifelse(d14_log2KD < -.2, "strong", fifelse(d14_log2KD < -.05, "weak", "NC"))]
if (nrow(bad)) { print(bad[1]); stop("Ambiguous or inconsistent Etv1 group") }
stopifnot(nrow(kd) == nrow(enh))
print(enh[1, .(locus, source_row, row5j, d8, d8_ctrl5j, d8_error, alternative_gap, group)])
print(enh[, .(n = .N, r = cor(d14, d14_ctrl5j), low = min(d14_log2KD), high = max(d14_log2KD)), by = group])

# 37b.2  Keep the actual H3K27ac enhancer widths ---------------------------
# Figure 4f shows variable spans. Extended Data 9c uses replicate signal
# differences to check the direction of the published Etv1 contrast.
ac <- as.data.table(read_xlsx(sheets[2], sheet = "Fig. 4f", skip = 3L,
                              col_names = FALSE, .name_repair = "unique_quiet"))[, 1:7]
setnames(ac, c("chrom", "start", "end", "d4", "d8", "d14", "d28"))
ac[, c("source_row", "locus") := .(.I + 3L, sprintf("ac%04d", .I))]
ac <- annotate_regions(ac)
etv <- as.data.table(read_xlsx(sheets[3], sheet = "Extended Data Fig. 9c", skip = 2L,
                               .name_repair = "unique_quiet"))
stopifnot(identical(names(etv)[-(1:3)], c("logFC","logCPM","LR","PValue","FDR","wt1","wt2","wt3","KD1","KD2","KD3")))
setnames(etv, 1:3, c("chrom", "start", "end"))
etv[, computed := (KD1 + KD2 + KD3) / 3 - (wt1 + wt2 + wt3) / 3]
etv[, direction := fifelse(logFC > 0, "gain", "loss")]
stopifnot(all(etv$computed * etv$logFC > 0), all(etv$FDR < .05), !anyNA(ac), !anyNA(etv))
etv[, c("source_row", "locus") := .(.I + 3L, sprintf("etv%04d", .I))]
etv <- annotate_regions(etv)
print(etv[, .N, by = .(autosomal, clean, direction)])
print(enh[, .(etv_loss = sum(overlaps_bed(.SD, etv[direction == "loss"])),
              any_etv = sum(overlaps_bed(.SD, etv)), total = .N), by = group])

# 37b.3  Compare six definitions before applying the contact masks ---------
# hGD intervals come from another study. Lab domains used this laboratory's
# own H3K27ac data. Transcript lists for the next section are in 14a.
hgd <- as.data.table(read_xlsx(hgd_file))
setnames(hgd, c("chrom", "start", "end", "hgd"))
lab <- fread(lab_file, header = FALSE, col.names = c("chrom", "start", "end", "locus"))
panels <- list(enh = enh, gene = gene, ac = ac, etv_ac = etv,
               hgd = annotate_regions(hgd), lab = annotate_regions(lab))
all_spans <- lapply(panels, function(p) merge_regions(p[autosomal == TRUE]))
overlap_rows <- list()
for (name in names(panels)) {
    p <- panels[[name]]
    write_precise(p, file.path(out, paste0(name, "_loci.tsv.gz")))
    q <- p[autosomal == TRUE]
    clean_spans <- merge_regions(q[clean == TRUE])
    fwrite(clean_spans, file.path(out, paste0(name, "_merged.tsv")), sep = "\t")
    spans <- all_spans[[name]]
    row <- data.table(panel = name, n = nrow(q), passing = sum(q$clean), span = sum(q$width),
                      mean_width = mean(q$width), over100kb = sum(q$width > 1e5),
                      n_merged = nrow(spans), unique_bp = sum(spans$end - spans$start))
    for (alt in names(panels)) {
        # Count original records and covered base pairs separately.
        row[[paste0("hits_", alt)]] <- sum(overlaps_bed(q, panels[[alt]]))
        shared <- GenomicRanges::intersect(as_bed_ranges(spans), as_bed_ranges(all_spans[[alt]]))
        row[[paste0("bp_", alt)]] <- sum(width(shared))
    }
    stopifnot(row[[paste0("bp_", name)]] == row$unique_bp)
    overlap_rows[[name]] <- row
}
overlap <- rbindlist(overlap_rows)
print(overlap[, .(panel, n, passing, n_merged, unique_bp, hits_lab, bp_lab)])
write_precise(overlap, file.path(out, "panel_overlap.tsv"))
cat("Saved six panels, their eligible merged spans and all overlaps in", out, "\n")
