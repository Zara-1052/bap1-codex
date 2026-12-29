# 07_regional_counts/section_07b_boundaries.R
# Which boundary of each reported region was lost in the BED conversion?
# Unit: a distinct autosomal gene or H2AK119ub annotation, tested or untested.
# Inputs: 03a GENCODE, 06a paired test rows, assay BEDs, unfiltered DiffBind
# results, the separate P12 summit export and genomic exclusion masks.
# Outputs: 07_regional_counts/bed/{adult,P12}_{genes,peaks}*.gz, tables/*_keys.rds,
# P12_duplicated_summit.tsv, omitted_adult_peaks.tsv
# Working directory: research/R
# Rscript 07_regional_counts/section_07b_boundaries.R

suppressPackageStartupMessages(library(dplyr))
source("shared/intervals.R")
repos <- Sys.getenv("BAP1_REPOS", "/data2/codex/repos")
mariner <- file.path(repos, "mariner_hi-c")
lab <- Sys.getenv("LAB_2", "/data2/rs_256")
p12 <- file.path(lab, "workdir/DPA/early/250823_Bap1_early_K119ub")
pi_dir <- file.path(repos, "early-modality/data/PI")
pi_stem <- c(adult = "adult/K119ub_fullpeak", P12 = "p12/P12_H2AK119ub")
peak_file <- c(adult = file.path(mariner, "peaks/diffbind/K119ub_diffbind_results_summit_appended_ap.txt"),
               P12 = file.path(p12, "250823_Bap1_early_K119ub_diffbind_results_ap.txt"))
gene_file <- file.path(mariner, "biomodal/downstream/modality/mm10/gencode.vM25.mouse.genes.annotation.bed.gz")
tables <- "07_regional_counts/tables"
bed_dir <- "07_regional_counts/bed"
for (d in c(tables, bed_dir)) dir.create(d, showWarnings = FALSE, recursive = TRUE)
autosomes <- paste0("chr", 1:19)
coordinates <- c("chrom", "start", "end")
read_three <- function(path) data.table::fread(path, header = FALSE, select = 1:3,
   col.names = coordinates, na.strings = c("NA", ""), data.table = FALSE)
cre <- read_three(file.path(mariner, "tads/cre_artifact_blacklist.bed"))
artifacts <- read_three(file.path(mariner, "abc/reference/mm10_merged_blacklist.bed"))

# 1. Match every reported gene, including those without a test. A symbol
# alone is insufficient. Restoring the final base gives the original GTF span.
supplied <- data.table::fread(gene_file, data.table = FALSE) %>%
  transmute(chrom = paste0("chr", Chromosome), start = Start, end = End,
            name = Name, Annotation) %>% filter(chrom %in% autosomes) %>% distinct()
coding <- data.table::fread("03_regions/tables/genes.tsv.gz", data.table = FALSE)
genes <- supplied %>% mutate(end = end + 1L) %>%
  left_join(select(coding, chrom, start, end, name, gene_id),
            by = c(coordinates, "name"), relationship = "one-to-one") %>% mutate(end = end - 1L)
unmatched <- filter(genes, is.na(gene_id))
if (nrow(unmatched)) stop("No GTF counterpart for ", unmatched$name[1])
cat(nrow(genes), "gene records linked by coordinates and symbol\n")

# 2. For peaks the missing base is on the left. The input assay was run
# on full spans for adult and summit windows for P12. Check the labels
# on the original scale before correcting the coordinates.
peak_regions <- function(age) {
  raw <- data.table::fread(peak_file[age], data.table = FALSE, na.strings = c("", "NA"))
  stopifnot(all(raw$width == raw$Peak_End - raw$Peak_Start + 1L),
            all(!is.na(raw$FDR) & !is.na(raw$Fold)),
            all(raw$FDR >= .05 | (raw$Conc_mut - raw$Conc_ctrl) * raw$Fold > 0))
  kind <- if (age == "adult") "Peak" else "Summit"
  p <- raw %>% mutate(chrom = .data[[paste0(kind, "_Chr")]], start = .data[[paste0(kind, "_Start")]],
    end = .data[[paste0(kind, "_End")]], Annotation = case_when(
       FDR >= .05 ~ "K119ub_Invariant", Fold > 0 ~ "K119ub_Up", TRUE ~ "K119ub_Down")) %>%
    filter(chrom %in% autosomes)
  parts <- lapply(c("up", "down", "invariant"), function(label) {
    path <- file.path(pi_dir, paste0(pi_stem[age], "_", label, ".bed"))
    read_three(path) %>% mutate(Annotation = paste0("K119ub_", tools::toTitleCase(label)))
  })
  provided <- bind_rows(parts)
  missing <- filter(provided, is.na(chrom))
  stopifnot(all(is.na(missing$start) & is.na(missing$end)))
  x <- filter(provided, chrom %in% autosomes)
  if (age == "P12") {
    duplicate <- p[duplicated(p[coordinates]) | duplicated(p[coordinates], fromLast = TRUE), ]
    print(duplicate)
    stopifnot(nrow(duplicate) == 2L, n_distinct(duplicate$Peak_Start) == 2L,
              all(duplicate$Annotation == "K119ub_Invariant"))
    data.table::fwrite(duplicate, file.path(tables, "P12_duplicated_summit.tsv"), sep = "\t")
    p <- distinct(p, chrom, start, end, Annotation, .keep_all = TRUE)
    x <- distinct(x)
    separate <- read_three(file.path(p12, "250823_Bap1_early_K119ub_summits_400bp.bed"))
    stopifnot(all(separate$end - separate$start == 401L), all(x$end - x$start == 400L))
    separate$start <- separate$start + 1L
    stopifnot(nrow(anti_join(x, separate, by = coordinates)) == 0)
  }
  stopifnot(!anyDuplicated(x[coordinates]), !anyDuplicated(p[coordinates]))
  key <- c(coordinates, "Annotation")
  unexplained <- anti_join(x, p, by = key)
  if (nrow(unexplained)) stop("Unmatched PI region ", unexplained$chrom[1], " ", unexplained$start[1])
  omitted <- anti_join(p, x, by = key)
  if (nrow(omitted)) {
    stopifnot(age == "adult", all(is.na(omitted$Summit_Chr)))
    data.table::fwrite(omitted, file.path(tables, "omitted_adult_peaks.tsv"), sep = "\t", na = "NA")
  }
  cat(age, nrow(x), "distinct autosomal peaks,", nrow(missing), "missing coordinates,",
      nrow(omitted), "additional unassigned peaks\n")
  x
}
adult_peaks <- peak_regions("adult")
early_peaks <- peak_regions("P12")

# 3. Preserve the row before autosomal filtering as source_idx. Append
# untested rows in chromosome name order. Label each candidate with a new
# zero-based row_id, including observations with no usable cytosines.
for (age in c("adult", "P12")) {
  peaks <- if (age == "adult") adult_peaks else early_peaks
  for (unit in c("genes", "peaks")) {
    input <- if (unit == "genes") genes else peaks
    key <- c(coordinates, "Annotation", if (unit == "genes") "name")
    label <- paste(age, unit, sep = "_")
    release <- data.table::fread(file.path("06_reported_regions/historical", paste0(label, ".tsv.gz")),
               data.table = FALSE, na.strings = "NA") %>%
      mutate(source_idx = row_number() - 1L) %>% filter(autosome)
    absent <- anti_join(release, input, by = key)
    if (nrow(absent)) stop("Missing reported annotation for ", absent$name[1])
    keys <- input %>%
      left_join(select(release, all_of(key), source_idx, analysis), by = key, relationship = "one-to-one") %>%
      arrange(source_idx, chrom, start, end) %>%
      mutate(archived = !is.na(source_idx), row_id = row_number() - 1L,
             zero_based_start = start - as.integer(unit == "peaks"),
             exclusive_end = end + as.integer(unit == "genes"))
    stopifnot(identical(keys$source_idx[keys$archived], release$source_idx))
    corrected <- transmute(keys, chrom, start = zero_based_start, end = exclusive_end)
    keys$eligible_mask <- !(overlaps_bed(corrected, cre) | overlaps_bed(corrected, artifacts))
    cat(label, sum(keys$archived), "historical,", sum(!keys$archived), "without a historical test\n")
    saveRDS(keys, file.path(tables, paste0(label, "_keys.rds")))

    # Export the restored coordinates in both standard BED and the supplied
    # assay format. A gene's stable key is retained in the fourth BED field.
    ordered <- keys %>% mutate(chr_number = as.integer(sub("^chr", "", chrom))) %>%
      arrange(chr_number, zero_based_start, exclusive_end)
    bed <- ordered[c("chrom", "zero_based_start", "exclusive_end")]
    bed$label <- if (unit == "genes") ordered$gene_id else ordered$Annotation
    annotated <- data.frame(Chromosome = ordered$chr_number, Start = bed$zero_based_start,
         End = bed$exclusive_end, Annotation = ordered$Annotation,
         Name = if (unit == "genes") ordered$name else
           paste0(bed$chrom, ":", bed$zero_based_start, "-", bed$exclusive_end))
    data.table::fwrite(bed, file.path(bed_dir, paste0(label, ".bed.gz")), sep = "\t",
                       col.names = FALSE, quote = FALSE)
    data.table::fwrite(annotated, file.path(bed_dir, paste0(label, "_regions.tsv.gz")), sep = "\t", quote = FALSE)
  }
}
cat("Saved annotated keys in", tables, "and restored intervals in", bed_dir, "\n")
