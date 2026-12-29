# 06_reported_regions/section_06a_release_rows.R
# Can we recover the exact units compared in the four released analyses?
# Unit: a chromosome, interval, name and annotation retained by modality.
# Inputs: original DMR BEDs, per-pool extracts, report metadata, artifact
# masks and adult H2AK119ub DiffBind records. Requires the 01a library key.
# Outputs: 06_reported_regions/tables/{adult,P12}_{genes,peaks}.rds plus
# original settings, observed duplicates and separate 12-digit historical tables.
# Working directory: research/R
# Rscript 06_reported_regions/section_06a_release_rows.R

suppressPackageStartupMessages(library(dplyr))
source("shared/intervals.R")
source("shared/formats.R")
repos <- Sys.getenv("BAP1_REPOS", "/data2/codex/repos")
m <- file.path(repos, "mariner_hi-c")
early <- file.path(repos, "early-modality")
adult <- file.path(m, "biomodal/downstream/modality/outputs/run-5/outputs_CG/Results")
folder <- c(adult_peaks = file.path(early, "Results/k119ub_adult_peaks.annotation"),
            adult_genes = file.path(adult, "gencode.vM25.mouse.genes.annotation"),
            P12_peaks = file.path(early, "Results/k119ub_p12_peaks.annotation"),
            P12_genes = file.path(early, "Results/gencode.vM25.mouse.genes.annotation"))
tables <- "06_reported_regions/tables"
historical <- "06_reported_regions/historical"
for (d in c(tables, historical)) dir.create(d, showWarnings = FALSE, recursive = TRUE)
libraries <- readRDS("01_measurements/tables/library_qc.rds")
ub_path <- file.path(m, "peaks/diffbind/K119ub_diffbind_results_summit_appended_ap.txt")
key <- c("Chromosome", "Start", "End", "Name", "Annotation")
autosomes <- paste0("chr", 1:19)
read_bed <- function(path) data.table::fread(path, header = FALSE, select = 1:3,
  col.names = c("chrom", "start", "end"), data.table = FALSE)
cre <- read_bed(file.path(m, "tads/cre_artifact_blacklist.bed"))
artifact <- read_bed(file.path(m, "abc/reference/mm10_merged_blacklist.bed"))
only <- function(pattern) {
  result <- Sys.glob(pattern)
  if (length(result) != 1) stop(pattern, " matched ", length(result), " files")
  result
}

# 1. Match each measurement to a differential test by the entire key.
# A P12 summit can occur under two labels. Remove only exact duplicate
# rows. The default historical decimal decoder is required for the old
# data products. Preserve the raw full-precision numerical version too.
pd <- reticulate::import("pandas", convert = FALSE)
read_release <- function(path, historical_parser) {
  if (!historical_parser) return(data.table::fread(path, sep = "\t", na.strings = c("NA", ""),
                                  data.table = FALSE, check.names = FALSE))
  reticulate::py_to_r(pd$read_csv(unname(path), sep = "\t"))
}
read_mark <- function(directory, mark, ids, historical_parser = FALSE) {
  dmr <- only(file.path(directory, paste0("DMR_*/DMR_", mark, "_*.bed")))
  extract <- only(file.path(directory, paste0("Extract_*/Extract_", mark, "_regional-frac_*.tsv.gz")))
  meta <- vapply(c(dmr = dmr, extract = extract), function(f)
    only(file.path(dirname(f), "modality_metadata*.json")), "")
  commands <- vapply(meta, function(path) jsonlite::read_json(path)$command, "")
  raw_test <- read_release(dmr, historical_parser)
  raw_pools <- read_release(extract, historical_parser)
  raw_test$Chromosome <- as.character(raw_test$Chromosome)
  raw_pools$Chromosome <- as.character(raw_pools$Chromosome)
  test_duplicates <- which(duplicated(raw_test))
  pool_duplicates <- which(duplicated(raw_pools))
  test <- distinct(raw_test)
  pools <- distinct(raw_pools)
  ambiguous <- test[duplicated(test[key]) | duplicated(test[key], fromLast = TRUE), key]
  if (nrow(ambiguous)) {
    print(head(ambiguous))
    stop("Unresolved DMR identity")
  }
  stopifnot(!anyDuplicated(pools[key]), all(is.finite(test$mod_difference)),
            all(test$dmr_qvalue >= 0 & test$dmr_qvalue <= 1),
            all(abs(test$mean_mod_group_2 - test$mean_mod_group_1 - test$mod_difference) < 1e-8))
  missing_test <- anti_join(pools, test, by = key)
  missing_fraction <- anti_join(test, pools, by = key)
  if (nrow(missing_fraction)) stop("Missing extracted fractions for ", missing_fraction$Name[1])
  effects <- test %>%
    select(all_of(key), num_contexts, mean_coverage, delta = mod_difference, p = dmr_pvalue,
           q = dmr_qvalue, ctrl = mean_mod_group_1, mut = mean_mod_group_2) %>%
    rename_with(function(x) paste0(mark, "_", x), c(delta, p, q, ctrl, mut))
  columns <- paste0(ids, "_num_", mark, "_region_frac")
  stopifnot(all(columns %in% names(pools)))
  names(pools)[match(columns, names(pools))] <- paste0(ids, "_", mark)
  paired <- inner_join(effects, pools, by = key, relationship = "one-to-one")
  counts <- data.frame(mark, tests = nrow(raw_test), extracts = nrow(raw_pools),
    removed_tests = length(test_duplicates), removed_extracts = length(pool_duplicates),
    untested_extracts = nrow(missing_test), missing_fractions = nrow(missing_fraction),
    retained = nrow(paired))
  list(data = paired, counts = counts, test_duplicates = test_duplicates,
       pool_duplicates = pool_duplicates, untested = missing_test[key], commands = commands,
       paths = c(dmr, extract, meta))
}
adult_ids <- libraries$sample_id[libraries$stage == "adult"]
mc <- read_mark(folder["adult_peaks"], "mc", adult_ids)
hmc <- read_mark(folder["adult_peaks"], "hmc", adult_ids)
print(mc$counts)
print(head(mc$untested))

# 2. Site count and coverage must agree between 5mCG and 5hmCG. Leave
# inherited coordinates as written to reconstruct the archived tests.
# The GTF and DiffBind endpoints are treated separately in the recount.
combine_marks <- function(mc, hmc, ids, label, historical_parser = FALSE) {
  join_by <- c(key, "num_contexts", "mean_coverage")
  paired <- inner_join(mc$data, hmc$data, by = join_by, relationship = "one-to-one") %>%
    rename(chrom = Chromosome, start = Start, end = End, name = Name) %>%
    mutate(chrom = paste0("chr", chrom), autosome = chrom %in% autosomes,
           classified_sum_delta = mc_delta + hmc_delta)
  stopifnot(nrow(paired) == nrow(mc$data), nrow(paired) == nrow(hmc$data))
  paired$cre <- overlaps_bed(paired, cre)
  paired$artifact <- overlaps_bed(paired, artifact)
  paired$clean <- !paired$cre & !paired$artifact
  paired$analysis <- paired$autosome & paired$clean
  for (mark in c("mc", "hmc")) for (gt in c("ctrl", "mut")) {
    members <- ids[grepl(paste0("-", gt, "-"), ids, fixed = TRUE)]
    stopifnot(length(members) == 4)
    delta <- rowMeans(paired[paste0(members, "_", mark)]) - paired[[paste0(mark, "_", gt)]]
    if (anyNA(delta[paired$autosome]) || max(abs(delta[paired$autosome])) >= .000501)
      stop("Group mean discrepancy in ", label, " ", mark, " ", gt)
  }
  if (label == "adult_peaks") {
    # In the released BED the inclusive peak start was copied directly.
    # Match the source columns here to preserve that historical decision.
    peaks <- read_release(ub_path, historical_parser) %>%
      select(chrom = Peak_Chr, start = Peak_Start, end = Peak_End, Fold, FDR, Conc_ctrl, Conc_mut)
    paired <- left_join(paired, peaks, by = c("chrom", "start", "end"), relationship = "one-to-one")
    stopifnot(all((paired$Annotation == "K119ub_Up") == (paired$Fold > 0 & paired$FDR < .05)),
              all((paired$Annotation == "K119ub_Down") == (paired$Fold < 0 & paired$FDR < .05)))
  }
  paired
}
adult_peaks <- combine_marks(mc, hmc, adult_ids, "adult_peaks")
print(count(adult_peaks, Annotation, analysis))

# 3. Save both forms. Other studies initially read tables written with
# 12 significant digits. This rounding is explicit and confined to that
# historical branch. The full precision tables are available for inspection.
record_counts <- files <- list()
for (label in names(folder)) {
  age <- sub("_.*", "", label)
  ids <- libraries$sample_id[libraries$stage == age]
  for (prior in c(FALSE, TRUE)) {
    m_data <- read_mark(folder[label], "mc", ids, prior)
    h_data <- read_mark(folder[label], "hmc", ids, prior)
    stopifnot(identical(m_data$commands, h_data$commands))
    joined <- combine_marks(m_data, h_data, ids, label, prior)
    path <- file.path(if (prior) historical else tables, paste0(label, ".rds"))
    saveRDS(joined, path)
    if (prior) {
      rounded <- joined
      for (field in names(rounded)[vapply(rounded, is.double, TRUE)]) {
        # Keep the character rendering through writing. Converting back
        # to double before fwrite changes two subnormal adult P values.
        rounded[[field]] <- sprintf("%.12g", rounded[[field]])
      }
      data.table::fwrite(rounded, file.path(historical, paste0(label, ".tsv.gz")), sep = "\t", quote = FALSE, na = "NA")
    } else {
      jsonlite::write_json(as.list(m_data$commands), file.path(tables, paste0(label, "_commands.json")),
                           auto_unbox = TRUE, pretty = TRUE)
      exclusions <- lapply(list(mc = m_data, hmc = h_data), function(x)
         x[c("test_duplicates", "pool_duplicates", "untested")])
      saveRDS(exclusions, file.path(tables, paste0(label, "_excluded.rds")))
      record_counts[[label]] <- bind_rows(m_data$counts, h_data$counts)
      files[[label]] <- c(m_data$paths, h_data$paths)
    }
  }
  cat(label, nrow(joined), "rows,", sum(joined$analysis), "clean autosomal\n")
}
history <- file.path(early, "plots/visualizations")
archived <- c(file.path(history, "tables", paste0("102_k119ub_",
      c("enrichment_fisher", "peak_dmr_summary", "quadrant_analysis"), ".tsv")),
      only(file.path(history, "102_k119ub_peak_methylation/102e*/*.pdf")),
      file.path(history, "102_k119ub_peak_methylation/102k_mc_vs_k119ub_scatter/102k_mc_vs_k119ub_scatter.pdf"),
      file.path(early, "viz_sections/section_102_k119ub_peak_methylation.R"),
      file.path(m, "biomodal/downstream/scripts/viz_sections/_shared_config.R"),
      file.path(early, "viz_sections/_shared_config.R"))
paths <- unique(c(archived, unlist(files, use.names = FALSE), ub_path))
source_files <- data.frame(file = paths, sha256 = vapply(paths, digest::digest, "", algo = "sha256", file = TRUE))
data.table::fwrite(source_files, file.path(tables, "sources.tsv"), sep = "\t")
data.table::fwrite(bind_rows(record_counts, .id = "release"), file.path(tables, "multiplicity.tsv"), sep = "\t")
cat("Saved four paired releases and separate exclusions in", tables, "and", historical, "\n")
