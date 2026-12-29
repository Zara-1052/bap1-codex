# 07_regional_counts/historical/section_07h_endpoint_attempts.R
# Why did the first two reconstructions stop at P12? Did changing the BED
# layout after the first successful recount affect coordinates?
# Unit: one annotation or one input chromosome. Historical diagnosis only.
# Inputs: P12 peak and summit files, original tile register, restored 07b keys.
# Outputs: historical/endpoint_attempts and the superseded gene layout as TSV.
# Working directory: research/R
# Rscript 07_regional_counts/historical/section_07h_endpoint_attempts.R

suppressPackageStartupMessages(library(dplyr))
lab <- Sys.getenv("LAB_2", "/data2/rs_256")
repos <- Sys.getenv("BAP1_REPOS", "/data2/codex/repos")
pi_dir <- file.path(repos, "early-modality/data/PI/p12")
peaks <- file.path(lab, "workdir/DPA/early/250823_Bap1_early_K119ub",
                   "250823_Bap1_early_K119ub_diffbind_results_ap.txt")
manifest <- "../investigations/acquisition/results/tiles.tsv"
tables <- "07_regional_counts/tables"
out <- "07_regional_counts/historical/endpoint_attempts"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
autosomes <- paste0("chr", 1:19)
coordinates <- c("chrom", "start", "end")

# 1. The first attempt assumed a unique summit for every tested peak.
# Keep both full spans in view. A repeated window can be counted once
# for its shared label without choosing between two different peak effects.
tested <- data.table::fread(peaks, data.table = FALSE) %>%
    transmute(chrom = Summit_Chr, start = Summit_Start, end = Summit_End,
              Peak_Start, Peak_End, Fold, FDR,
              label = case_when(FDR >= .05 ~ "invariant", Fold > 0 ~ "up", TRUE ~ "down")) %>%
    filter(chrom %in% autosomes)
read_annotation <- function(label) {
    path <- file.path(pi_dir, paste0("P12_H2AK119ub_", label, ".bed"))
    data.table::fread(path, select = 1:3, header = FALSE, col.names = coordinates,
                      data.table = FALSE) %>%
        mutate(label = label, input_row = row_number()) %>% filter(chrom %in% autosomes)
}
provided <- bind_rows(lapply(c("up", "down", "invariant"), read_annotation))
first_failed <- anyDuplicated(provided[coordinates]) > 0L || anyDuplicated(tested[coordinates]) > 0L
repeated <- tested %>% add_count(chrom, start, end, name = "full_peaks") %>%
    filter(full_peaks > 1L)
repeated_input <- provided %>% semi_join(repeated, by = coordinates)
print(repeated)
print(repeated_input)
stopifnot(first_failed, nrow(repeated) == 2L, nrow(repeated_input) == 2L,
          n_distinct(repeated$Peak_Start) == 2L, all(repeated$label == "invariant"),
          all(repeated_input$label == "invariant"))
unique_summits <- distinct(tested, chrom, start, end, label)
unique_input <- distinct(provided, chrom, start, end, label)
stopifnot(!anyDuplicated(unique_summits[coordinates]), !anyDuplicated(unique_input[coordinates]),
          setequal(unique_summits, unique_input))
data.table::fwrite(repeated_input, file.path(out, "repeated_input.tsv"), sep = "\t")

# 2. The second attempt passed the interval join. The original file
# integrity check then looked for the uppercase age in a lowercase header.
tiles <- data.table::fread(manifest, data.table = FALSE)
lookups <- data.frame(age = c("adult", "P12"), key = c("adult", "P12")) %>%
    mutate(available = key %in% names(tiles), corrected_key = tolower(key),
           now_available = corrected_key %in% names(tiles))
print(lookups)
stopifnot(identical(lookups$available, c(TRUE, FALSE)), all(lookups$now_available))
hashes <- tiles[, c("chrom", lookups$corrected_key)]
stopifnot(identical(hashes$chrom, autosomes),
          all(grepl("^[0-9a-f]{64}$", c(hashes$adult, hashes$p12))))
data.table::fwrite(lookups, file.path(out, "manifest_keys.tsv"), sep = "\t")

# 3. The next version exported a symbol in field five, which BED readers
# interpret as a score. Preserve that layout here as a labeled TSV. Use
# the standard BED4 and annotated region tables from 07b for new work.
for (age in c("adult", "P12")) {
    genes <- readRDS(file.path(tables, paste0(age, "_genes_keys.rds"))) %>%
        arrange(match(chrom, autosomes), zero_based_start, exclusive_end) %>%
        select(chrom, zero_based_start, exclusive_end, gene_id, name)
    genes$valid_bed_score <- grepl("^[0-9]{1,3}$|^1000$", genes$name)
    print(head(genes[!genes$valid_bed_score, ], 1))
    cat(age, sum(!genes$valid_bed_score), "of", nrow(genes), "symbols are not BED scores\n")
    data.table::fwrite(genes, file.path(out, paste0(age, "_historical_fields.tsv.gz")), sep = "\t")
}
cat("Saved the superseded formats and failed lookups in", out, "\n")
