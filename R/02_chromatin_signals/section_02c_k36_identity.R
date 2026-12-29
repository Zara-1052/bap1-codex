# 02_chromatin_signals/section_02c_k36_identity.R
# Does the H3K36me2 file named ctrl4 twice resemble a control or a mutant?
# Unit: mark and individual animal. Independent checks are indexed by library.
# Inputs: K36 preparation/mix/submission sheets, 01f donor table, 02a tracks,
# reported exon coordinates, the Cre mask, and the individual K36 BigWigs.
# Outputs: tables/k36_to_pools.tsv, K36_age_intervals.tsv, marker_coordinates.tsv,
# k36_markers.tsv, figures/k36_identity.pdf
# Working directory: research/R
# Rscript 02_chromatin_signals/section_02c_k36_identity.R

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
})
source("shared/formats.R")
tables <- "02_chromatin_signals/tables"
figures <- "02_chromatin_signals/figures"
dir.create(figures, recursive = TRUE, showWarnings = FALSE)
records <- Sys.getenv("RECORDS", "/data2/codex/work/downloads/lab_records")
repos <- Sys.getenv("BAP1_REPOS", "/data2/codex/repos")
adult <- read.delim("01_measurements/tables/adult_evoC.tsv")
tracks <- read.delim(file.path(tables, "chromatin_tracks.tsv"))
exon_path <- "../investigations/rna/tables/bap1_exon_coverage.tsv"
cre_path <- file.path(repos, "mariner_hi-c/tads/cre_artifact_blacklist.bed")
sheet <- function(id, range, tab = 1) {
  as.matrix(readxl::read_excel(file.path(records, paste0(id, ".xlsx")), sheet = tab,
    range = range, col_names = FALSE, col_types = "text", .name_repair = "minimal"))
}

# 1. Match the three donor lists independently of the file names.
me3 <- sheet("F0AGU51MFU1", "A1:N175")
me2 <- sheet("F0AGU51MFU1", "A1:N62", 2)
submitted <- sheet("F0AKA8QB58T", "A1:B52")
mixed <- sheet("F0AK83QRCHL", "A1:B32")
tags <- me3[3:14, 8:11]
stopifnot(all(tags == me3[87:98, 9:12]), all(tags == me2[3:14, 10:13]))
animals <- data.frame(tag = as.integer(tags[, 3]), sex = tags[, 1],
  condition = sub(" .*", "", tags[, 2]), rep = as.integer(sub(".* ", "", tags[, 2])),
  dob = as.Date(tags[, 4], "%y%m%d"))
stopifnot(all(animals$sex == ifelse(animals$rep <= 3, "M", "F")),
          all(animals$condition == rep(c("ctrl", "mut"), 6)), !anyDuplicated(animals$tag))

# 2. Preparation indices 1–12 for me3 became 37–48 on submission. Use the
# submitted stem and sequencing index to identify the physical track.
label_track <- function(mark, preparation, rows, initial_index, manifest_rows, reagent_row) {
  planned <- preparation[rows, 7]
  mark_name <- paste0("H3K36me", substr(mark, 6, 6))
  reagent <- preparation[reagent_row, 2]
  expected <- paste("260221 index", initial_index, "Bap1 Math1",
                    paste0(animals$condition, animals$rep), mark_name)
  delivered <- submitted[manifest_rows, 1]
  stopifnot(reagent == paste0(mark_name, " (AM)"), all(expected == planned),
            all(delivered == mixed[manifest_rows - 20, 2]), all(submitted[manifest_rows, 2] == "CJF 33"))
  stems <- paste0(gsub(" ", "_", delivered), "_S", manifest_rows - 26, "_L003_")
  hit <- vapply(stems, function(s) {
    ix <- which(grepl(s, tracks$relative, fixed = TRUE))
    if (length(ix) != 1L) stop("Cannot uniquely identify ", s)
    ix
  }, 0L)
  label <- vapply(strsplit(delivered, " "), "[", "", 6L)
  stopifnot(all(tracks$mark[hit] == mark), all(tracks$condition[hit] == animals$condition),
            all(tracks$replicate[hit] == animals$rep))
  data.frame(animals, mark, prep_row = rows, prep_name = planned, assay_sheet = "F0AGU51MFU1",
     reagent, reagent_row, manifest = "F0AKA8QB58T", manifest_row = manifest_rows,
     submitted_label = delivered, mismatch = label != paste0(animals$condition, animals$rep),
     track = tracks$track[hit], role = tracks$role[hit], row.names = NULL)
}
labels2 <- label_track("k36me2", me2, 17:28, 14:25, 27:38, 61)
labels3 <- label_track("k36me3", me3, 101:112, 1:12, 40:51, 171)
k36 <- bind_rows(labels2, labels3) %>%
  left_join(select(adult, tag, condition, sex, sample, batch), by = c("tag", "condition", "sex"),
            relationship = "many-to-one") %>% arrange(rep, condition, mark)
unlinked <- filter(k36, is.na(sample))
stopifnot(!nrow(unlinked), all(k36$batch == 2), n_distinct(k36$track) == 24)
print(filter(k36, mismatch) %>% select(tag, prep_name, submitted_label, track))
# Elapsed days to the dated preparation sheet approximate age only if
# collection coincided with preparation.
ages <- k36 %>% transmute(track, tag, sex, condition, dob,
                          interval_days = as.integer(as.Date("2026-02-21") - dob))
print(count(ages, sex, interval_days, condition))

# 3. Compare the suspect library at known Cre and deletion landmarks.
# These regions are excluded from primary biological comparisons. Derive
# the Bap1 intervals from the first and last exon of each segment.
exons <- read.delim(exon_path) %>% distinct(exon, chrom, start, end) %>% arrange(exon)
stopifnot(nrow(exons) == 17L, all(exons$chrom == "chr14"))
span <- function(label, exon_numbers) {
  e <- filter(exons, exon %in% exon_numbers)
  data.frame(marker = label, chrom = "chr14", start = min(e$start), end = max(e$end))
}
cre <- read.delim(cre_path, header = FALSE)
regions <- bind_rows(span("bap1_6_12", 6:12), span("left", 1:5), span("right", 13:17),
  data.frame(marker = c("Atoh1", "insertion"), chrom = cre$V1[1:2], start = cre$V2[1:2], end = cre$V3[1:2]),
  data.frame(marker = c("chrX", "chrY"), chrom = c("chrX", "chrY"),
             start = c(12000000, 2000000), end = c(13000000, 5000000)))
windows <- bind_rows(regions, data.frame(marker = c("Atoh1_left", "Atoh1_right"), chrom = "chr6",
  start = c(64675000, 64735000), end = c(64725000, 64785000)))

# Each run contributes in proportion to its intersection with the marker.
# Inspect the first overlapping positions in 'runs' for a single library.
marker_signal <- function(path, w) {
  runs <- read_bigwig(path, w$chrom, w$start, w$end)
  covered <- pmin(runs$end, w$end) - pmax(runs$start, w$start)
  if (!length(covered)) return(NA_real_)
  sum(runs$value * covered) / sum(covered)
}
suspect <- filter(tracks, track %in% k36$track[k36$mismatch])
print(marker_signal(suspect$path, filter(windows, marker == "Atoh1")))
measurements <- lapply(k36$track, function(name) {
  path <- tracks$path[match(name, tracks$track)]
  signal <- vapply(seq_len(nrow(windows)), function(i) marker_signal(path, windows[i, ]), 0)
  data.frame(track = name, as.list(setNames(signal, windows$marker)))
})
markers <- k36 %>% select(track, condition, mark, rep, tag, sex, mismatch) %>%
  left_join(bind_rows(measurements), by = "track", relationship = "one-to-one") %>%
  mutate(bap1_ratio = 2 * bap1_6_12 / (left + right),
         Atoh1_ratio = 2 * Atoh1 / (Atoh1_left + Atoh1_right))
print(markers %>% select(track, mismatch, Atoh1, Atoh1_ratio, bap1_ratio))

# 4. Compare levels within each mark. The preparation label determines
# colour. A distinct symbol flags the conflict before the paired exclusion.
p <- ggplot(markers, aes(Atoh1_ratio, bap1_ratio, colour = condition, shape = mismatch)) +
  geom_point(size = 3) +
  geom_text(data = filter(markers, mismatch), label = "S8", nudge_y = .11, show.legend = FALSE) +
  facet_wrap(~ mark, scales = "free_x", labeller = as_labeller(c(k36me2 = "H3K36me2", k36me3 = "H3K36me3"))) +
  scale_colour_manual(values = c(ctrl = "#176487", mut = "#B74B23"), labels = c("Control", "Mutant")) +
  scale_shape_manual(values = c("FALSE" = 16, "TRUE" = 17), labels = c("Agrees", "Conflicts")) +
  labs(x = "Atoh1 signal / mean flank signal", y = "Bap1 exons 6–12 / mean flank signal",
       colour = "Preparation", shape = "Submission",
       title = "Library identity at Cre and Bap1 landmarks") +
  theme_classic(base_size = 11) + theme(legend.position = "bottom")
data.table::fwrite(k36, file.path(tables, "k36_to_pools.tsv"), sep = "\t")
data.table::fwrite(ages, file.path(tables, "K36_age_intervals.tsv"), sep = "\t")
data.table::fwrite(regions, file.path(tables, "marker_coordinates.tsv"), sep = "\t")
data.table::fwrite(markers, file.path(tables, "k36_markers.tsv"), sep = "\t", na = "NA")
ggsave(file.path(figures, "k36_identity.pdf"), p, width = 8, height = 4.7, device = cairo_pdf)
cat("Saved label and marker tables in", tables, "and identity figure in", figures, "\n")
