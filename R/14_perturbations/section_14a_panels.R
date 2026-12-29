# 14_perturbations/section_14a_panels.R
# Which transcripts did Zhao and colleagues select after each knockdown?
# Unit    One transcript row in a published table or figure
# Inputs  Supplementary Table 3, Figure 6c, Extended Data 9f and 9g, mm10 masks
# Outputs 14_perturbations/tables/perturbed_transcripts.tsv.gz and long_transcripts.tsv.gz
# From research/R run   Rscript 14_perturbations/section_14a_panels.R

suppressPackageStartupMessages({
  library(GenomicRanges)
  library(dplyr)
  library(readxl)
})
workbooks <- "/data2/codex/work/downloads/nuclear"
mask_root <- "/data2/codex/repos/mariner_hi-c"
fai <- "/data2/codex/work/reference_data/mm10.fa.fai"
out <- "14_perturbations/tables"
dir.create(out, showWarnings = FALSE, recursive = TRUE)
source_files <- file.path(workbooks, sprintf("41556_2026_2043_MOESM%d_ESM.xlsx", 3:5))
source_sha <- vapply(source_files, function(f) digest::digest(file = f, algo = "sha256"), character(1))
print(source_sha)
write.table(data.frame(path = source_files, sha256 = source_sha), file.path(out, "panel_sources.tsv"),
            row.names = FALSE, sep = "\t", quote = FALSE)
paper_q <- .01
paper_log2_threshold <- .585
autosomes <- paste0("chr", 1:19)

# 14a.1  Preserve the three side-by-side lists in Supplementary Table 3
# Read as text first. Headers occupy two lines. Retain original Excel row
# numbers before discarding empty cells below the shorter lists.
table_3 <- as.data.frame(read_xlsx(source_files[1], sheet = "Supplementary Table 3",
                                  col_names = FALSE, col_types = "text", .name_repair = "unique_quiet"))
published_block <- function(first, n_control, n_kd, perturbation, preparation) {
  control <- paste0("ctrl", seq_len(n_control))
  kd <- paste0("perturbed", seq_len(n_kd))
  fields <- c("tx","name","logFC","logCPM","LR","PValue","FDR", control, kd)
  columns <- first + seq_along(fields) - 1L
  headings <- as.character(table_3[2, columns])
  stopifnot(identical(headings[seq_len(7L + n_control)],
                      c("transcript ID","Symbol","logFC","logCPM","LR","PValue","FDR",control)))
  x <- table_3[-(1:2), columns]
  names(x) <- fields
  x$source_row <- 2L + seq_len(nrow(x))
  x <- filter(x, !is.na(tx))
  x[fields[-(1:2)]] <- lapply(x[fields[-(1:2)]], as.numeric)
  x$control_obs <- rowMeans(x[control])
  x$treated_obs <- rowMeans(x[kd])
  # Check the printed log2 CPM direction against the authors' edgeR contrast.
  # The mean difference does not replace the published likelihood-ratio fit.
  x$computed <- x$treated_obs - x$control_obs
  x$perturbation <- perturbation
  x$type <- preparation
  x$over_threshold <- abs(x$logFC) > paper_log2_threshold
  x$direction <- ifelse(x$logFC < 0, "loss", "gain")
  bad <- filter(x, duplicated(tx) | is.na(FDR) | FDR >= paper_q |
                is.na(computed * logFC) | computed * logFC <= 0)
  if (nrow(bad)) { print(head(bad)); stop("Check direction and membership in ", perturbation) }
  x
}
# Brd4 used ribosome-associated RNA (sync-TRAP). Etv1 and Top1/2b used
# sorted nuclei (FANS). Keep these experiments distinct.
brd4 <- published_block(41, 7, 11, "brd4", "syncTRAP")
print(brd4[1:3, c("source_row","tx","name","logFC","computed","FDR")])
etv1 <- published_block(21, 6, 6, "etv1", "FANS")
top <- published_block(1, 6, 6, "top1_2b", "FANS")
published <- bind_rows(top, etv1, brd4)
print(with(published, table(perturbation, direction)))
symbol_directions <- published %>%
  group_by(perturbation, name) %>%
  summarise(n_directions = n_distinct(direction), .groups = "drop")
print(count(symbol_directions, perturbation, n_directions))
readr::write_tsv(published, file.path(out, "perturbed_transcripts.tsv.gz"), num_threads = 1)

# 14a.2  Recover distinct lists from the contact figures
# A listed transcript may have a direction but no numerical fold change in
# Table 3. Treat that measurement as missing instead of assigning zero.
# Keep the figure coordinates exactly as printed. The original comparisons
# use them as zero-based half-open spans. GRanges adds one at the left edge.
sizes <- read.delim(fai, header = FALSE)
chrom_length <- setNames(sizes[[2]], sizes[[1]])
bed_ranges <- function(f) {
  bed <- read.delim(f, header = FALSE)
  GRanges(bed[[1]], IRanges(bed[[2]] + 1L, bed[[3]]))
}
cre_mask <- bed_ranges(file.path(mask_root, "tads/cre_artifact_blacklist.bed"))
artifact_mask <- bed_ranges(file.path(mask_root, "abc/reference/mm10_merged_blacklist.bed"))
contact_panel <- function(file, sheet, headers, columns, mark, panel) {
  sheet_data <- as.data.frame(read_xlsx(file, sheet = sheet, col_names = FALSE, col_types = "text",
                                        .name_repair = "unique_quiet"))
  rows <- sheet_data[-seq_len(headers), seq_along(columns)]
  names(rows) <- columns
  numeric_cols <- setdiff(columns, c("chrom","strand","tx","name"))
  rows[numeric_cols] <- lapply(rows[numeric_cols], as.numeric)
  rows$source_row <- seq_len(nrow(rows)) + headers
  stopifnot(!anyNA(rows$tx), all(rows$chrom %in% c(autosomes,"chrX","chrY")),
            all(rows$start >= 0 & rows$end <= chrom_length[rows$chrom]),
            all(rows$start == floor(rows$start) & rows$end == floor(rows$end)),
            all(rows$end > rows$start))
  rows$width <- rows$end - rows$start
  rows$center <- floor((rows$start + rows$end) / 2)
  rows$autosomal <- rows$chrom %in% autosomes
  loci <- GRanges(rows$chrom, IRanges(rows$start + 1L, rows$end))
  rows$cre <- overlapsAny(loci, cre_mask, ignore.strand = TRUE)
  rows$artifact <- overlapsAny(loci, artifact_mask, ignore.strand = TRUE)
  rows$clean <- !(rows$cre | rows$artifact)
  selected <- published %>%
    filter(perturbation == mark) %>%
    select(tx, name, logFC, direction, over_threshold)
  # Save the mask flags. This transcript comparison does not filter on them.
  left_join(rows, selected, by = c("tx","name"), relationship = "many-to-one") %>%
    mutate(group = panel)
}
brd4_loss <- contact_panel(source_files[2], "Fig. 6c", 4,
    c("chrom","start","end","tx","name","ctrl8","kd8","ctrl14","kd14"), "brd4","brd4_loss")
etv1_loss <- contact_panel(source_files[3], "Extended Data Fig. 9f", 4,
    c("chrom","start","end","strand","tx","name","ctrl8","ctrl8_gd","kd8","kd8_gd",
      "ctrl14","ctrl14_gd","kd14","kd14_gd"), "etv1","etv1_loss")
etv1_gain <- contact_panel(source_files[3], "Extended Data Fig. 9g", 3,
    c("chrom","start","end","strand","tx","name","ctrl14","kd14"), "etv1","etv1_gain")
long_transcripts <- bind_rows(brd4_loss, etv1_loss, etv1_gain)
no_numeric_effect <- filter(long_transcripts, is.na(logFC))
print(long_transcripts %>% group_by(group) %>%
        summarise(rows = n(), unique_ids = n_distinct(tx), missing = sum(is.na(logFC)),
                  shorter_or_equal_100kb = sum(width <= 1e5),
                  opposite = sum(direction != sub(".*_", "", group), na.rm = TRUE),
                  below_threshold = sum(!over_threshold, na.rm = TRUE)))
readr::write_tsv(long_transcripts, file.path(out, "long_transcripts.tsv.gz"), num_threads = 1)
cat("Saved the significant and contact lists separately in", out, "\n")
