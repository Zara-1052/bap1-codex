# 03_regions/section_03a_genes_and_peaks.R
# Which genomic intervals represent genes, peaks and compartments?
# Unit: one GENCODE gene, peak with its unfiltered source row, island or 25 kb bin.
# Inputs: mm10 GTF vM25, DUET annotation, adult DiffBind peaks, BED landmarks,
# two artifact masks, and P13/adult HOMER compartment files.
# Outputs: 03_regions/tables/*.tsv.gz, region_sources.tsv
# Working directory: research/R
# Rscript 03_regions/section_03a_genes_and_peaks.R

suppressPackageStartupMessages(library(dplyr))
source("shared/intervals.R")
data.table::setDTthreads(2L)
repos <- Sys.getenv("BAP1_REPOS", "/data2/codex/repos")
mariner <- file.path(repos, "mariner_hi-c")
lab <- Sys.getenv("LAB_2", "/data2/rs_256")
plots <- Sys.getenv("LAB_PLOTS", "/data/rs_256/genomewide_plots")
tables <- "03_regions/tables"
dir.create(tables, showWarnings = FALSE, recursive = TRUE)
autosomes <- paste0("chr", 1:19)
gtf_file <- file.path(mariner, "abc/reference/gencode.vM25.annotation.gtf.gz")
duet <- file.path(mariner, "biomodal/downstream/modality/mm10")
gene_file <- file.path(duet, "gencode.vM25.mouse.genes.annotation.bed.gz")
cgi_file <- file.path(duet, "gencode.vM25.mouse.cpg_islands.annotation.bed.gz")
pc_files <- setNames(file.path(lab, "hic/Homer_ref", c("P13_compartments.txt", "adult_compartments.txt")),
                     c("P13", "adult"))
cre_file <- file.path(mariner, "tads/cre_artifact_blacklist.bed")
mask_file <- file.path(mariner, "abc/reference/mm10_merged_blacklist.bed")
adj_threshold <- 0.05
one_file <- function(pattern) {
  found <- Sys.glob(pattern)
  if (length(found) != 1L) stop(pattern, " matched ", length(found), " files")
  found
}
landmarks <- c(
  peak_ctrl_ac = file.path(mariner, "peaks/intersect/P60_K27ac_ctrl_intersect.bed"),
  peak_ctrl_atac = file.path(mariner, "peaks/atac_seq/consensus_control.bed"),
  ctcf_peak = file.path(mariner, "peaks/CTCF.bed"),
  ctcf_motif = file.path(mariner, "peaks/ctcf_motifs_mm10.bed"),
  wt_active_enh = one_file(file.path(plots, "*EmissionState12-activeenhancer.bed")),
  wt_active_prom = one_file(file.path(plots, "*EmissionState12-activepromoter.bed")),
  wt_biv = one_file(file.path(plots, "*EmissionState3-bivalent.bed")),
  wt_poly = one_file(file.path(plots, "*EmissionState2-facultativeheterochromatin.bed")))
prefixes <- c(ub = "K119ub", atac = "ATAC_allATAC", me3 = "K27me3", ac = "K27ac")
peak_files <- setNames(file.path(mariner, "peaks/diffbind",
          paste0(prefixes, "_diffbind_results_summit_appended_ap.txt")), names(prefixes))
peak_files["ring"] <- one_file(file.path(lab, "workdir/DPA/fin_forfigures/260929_adult_Ring1B_3rep",
                                        "*diffbind_results_ap.txt"))
save_regions <- function(x, name) {
  data.table::fwrite(x, file.path(tables, paste0(name, ".tsv.gz")), sep = "\t", na = "NA")
}

# 1. One gene per versioned identifier. GTF endpoints are both inclusive.
# The zero-based TSS of a minus-strand gene is the final included base.
g <- rtracklayer::import(gtf_file, format = "gtf", feature.type = "gene")
genes <- data.frame(chrom = as.character(GenomeInfoDb::seqnames(g)),
  start = BiocGenerics::start(g) - 1L, end = BiocGenerics::end(g),
  gene_id = g$gene_id, name = g$gene_name, strand = as.character(BiocGenerics::strand(g)),
  gene_type = g$gene_type) %>%
  filter(chrom %in% autosomes) %>%
  mutate(tss = if_else(strand == "+", start, end - 1L),
         ensembl = sub("[.].*$", "", gene_id), center = (start + end) %/% 2L,
         ambiguous_symbol = duplicated(name) | duplicated(name, fromLast = TRUE))
stopifnot(!anyDuplicated(genes$gene_id))
print(genes %>% filter(name %in% c("Bap1", "Kirrel3", "Ank3")))

# 2. Preserve both release endpoints. Check for ambiguous and missing matches
# before requiring the one-base offset in the assay annotation.
annotation <- function(path) {
  x <- data.table::fread(path, data.table = FALSE, colClasses = c(Chromosome = "character"))
  x %>% rename(chrom = Chromosome, start = Start, end = End) %>%
    mutate(chrom = paste0("chr", chrom)) %>% filter(chrom %in% autosomes)
}
reported <- annotation(gene_file) %>% rename(name = Name, evoC_end = end) %>%
  mutate(annotation_row = row_number())
crosswalk <- reported %>%
  left_join(select(genes, chrom, start, name, end, gene_id), by = c("chrom", "start", "name"),
            relationship = "many-to-many") %>%
  mutate(end_difference = evoC_end - end)
print(count(crosswalk, end_difference))
unmatched <- crosswalk %>% filter(is.na(end_difference) | end_difference != -1)
matched <- crosswalk %>% filter(end_difference == -1)
stopifnot(!anyDuplicated(matched$gene_id), nrow(matched) >= .98 * nrow(reported))
genes$in_evoC <- genes$gene_id %in% matched$gene_id
genes$evoC_end <- matched$evoC_end[match(genes$gene_id, matched$gene_id)]
save_regions(crosswalk, "annotation_crosswalk")
save_regions(genes, "all_genes")

# 3. Exclude sequence artifacts separately from other annotation overlaps.
# Each full gene overlaps itself once. A second hit means another protein-
# coding gene shares at least one base, including on the other strand.
read_bed <- function(path) {
  data.table::fread(path, header = FALSE, select = 1:3, col.names = c("chrom", "start", "end"),
                    data.table = FALSE)
}
cre <- read_bed(cre_file)
artifact_regions <- read_bed(mask_file)
flag_regions <- function(regions) {
  regions$cre <- overlaps_bed(regions, cre)
  regions$artifact <- overlaps_bed(regions, artifact_regions)
  regions$clean <- !(regions$cre | regions$artifact)
  regions
}
coding <- genes %>% filter(gene_type == "protein_coding") %>% flag_regions()
coding_gr <- as_bed_ranges(coding)
coding$overlapping_gene <- GenomicRanges::countOverlaps(coding_gr, coding_gr, ignore.strand = TRUE) > 1
islands <- annotation(cgi_file) %>% mutate(center = (start + end) %/% 2L) %>% flag_regions()
annotations <- lapply(landmarks, read_bed)
annotations$cgi <- islands
annotations$protein_body <- coding
ctcf <- annotations$ctcf_peak %>% filter(chrom %in% autosomes) %>% distinct() %>%
  mutate(center = (start + end) %/% 2L) %>% flag_regions()
print(count(coding, in_evoC, clean, overlapping_gene))
save_regions(coding, "genes")
save_regions(islands, "islands")
save_regions(ctcf, "ctcf")

# 4. Keep the full peak even if its summit cannot define a centered window.
# 'other' denotes FDR >= 0.05. The Fold sign is mutant minus control.
annotate_peaks <- function(path) {
  raw <- data.table::fread(path, data.table = FALSE, na.strings = c("NA", ""))
  stopifnot(all(raw$Peak_End - raw$Peak_Start + 1 == raw$width))
  x <- raw %>% mutate(source_row = row_number()) %>% filter(Peak_Chr %in% autosomes) %>%
    mutate(chrom = Peak_Chr, start = Peak_Start - 1L, end = Peak_End,
           direction = case_when(FDR >= adj_threshold ~ "other", Fold > 0 ~ "gain",
                                 Fold < 0 ~ "loss", TRUE ~ "unclassified"),
           center = (Summit_Start + Summit_End) %/% 2L - 1L,
           valid_summit = coalesce(Summit_Chr == chrom & start <= center & center < end &
                                    Summit_End - Summit_Start == 400L, FALSE),
           center = if_else(valid_summit, center, -1L)) %>%
    select(chrom, start, end, center, source_row, width, valid_summit, Conc, Conc_mut,
           Conc_ctrl, Fold, FDR, direction)
  bad_sign <- filter(x, FDR < adj_threshold, (Conc_mut - Conc_ctrl) * Fold <= 0)
  if (nrow(bad_sign)) stop("Unexpected sign in ", path, " row ", bad_sign$source_row[1])
  duplicate <- duplicated(x[c("chrom", "center")]) | duplicated(x[c("chrom", "center")], fromLast = TRUE)
  x$valid_summit <- x$valid_summit & !duplicate
  x <- flag_regions(x)
  x$any_body <- overlaps_bed(x, coding)
  x$any_island <- overlaps_bed(x, islands)
  q <- x %>% mutate(start = center - 200L, end = center + 201L)
  for (name in names(annotations)) x[[name]] <- x$valid_summit & overlaps_bed(q, annotations[[name]])
  # Position distance uses the two bracketing starts. GRanges::distance()
  # counts intervening bases, which would differ by one for separated sites.
  nearest_start <- function(g) {
    d <- rep(-1L, nrow(x))
    for (chr in autosomes) {
      i <- which(x$valid_summit & x$chrom == chr)
      starts <- sort(g$tss[g$chrom == chr])
      pos <- x$center[i]
      j <- findInterval(pos, starts)
      d[i] <- pmin(abs(pos - starts[pmax(1L, j)]), abs(pos - starts[pmin(length(starts), j + 1L)]))
    }
    d
  }
  x$tss_dist <- nearest_start(genes)
  x$tss_dist_coding <- nearest_start(coding)
  x
}
ub <- annotate_peaks(peak_files["ub"])
print(count(ub, direction, valid_summit))
print(head(filter(ub, !valid_summit) %>% select(chrom, start, end, center, source_row)))
save_regions(ub, "ub")
for (mark in c("atac", "me3", "ac", "ring")) {
  peaks <- annotate_peaks(peak_files[mark])
  cat(mark, nrow(peaks), "peaks,", sum(peaks$valid_summit), "valid centers\n")
  save_regions(peaks, mark)
}

# 5. At a fixed compartment bin do all six columns point to the intended
# Hi-C samples? Preserve their signs and compare the two raw group means.
pc_labels <- c(paste0("ctrl_M", 1:3), paste0("mut_M", 1:3))
for (age in names(pc_files)) {
  pc <- data.table::fread(pc_files[age], select = c(2:4, 20:26, 28), sep = "\t",
                          header = TRUE, data.table = FALSE, quote = "")
  stopifnot(identical(names(pc)[1:3], c("seqnames", "start", "end")),
            all(mapply(function(id, nm) grepl(paste0("/", id, "/"), nm, fixed = TRUE),
                       pc_labels, names(pc)[4:9])))
  names(pc) <- c("chrom", "start", "end", pc_labels, "difference", "padj")
  pc <- pc %>% filter(chrom %in% autosomes) %>%
    mutate(wt = (ctrl_M1 + ctrl_M2 + ctrl_M3) / 3,
           mutant = (mut_M1 + mut_M2 + mut_M3) / 3, delta = mutant - wt) %>% flag_regions()
  stopifnot(!anyDuplicated(pc[c("chrom", "start")]), all(pc$start %% 25000 == 0))
  cat(age, nrow(pc), "bins. Largest discrepancy with recorded PC1 difference",
      max(abs(pc$delta - pc$difference), na.rm = TRUE), "\n")
  save_regions(pc, paste0(age, "_pc1"))
}
files <- c(gtf_file, gene_file, cgi_file, pc_files, landmarks, cre_file, mask_file, peak_files)
sources <- data.frame(path = unname(files), sha256 = unname(vapply(files, digest::digest, "",
                     file = TRUE, algo = "sha256")))
data.table::fwrite(sources, file.path(tables, "region_sources.tsv"), sep = "\t")
cat("Saved all region definitions and input hashes in", tables, "\n")
