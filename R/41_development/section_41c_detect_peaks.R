# 41_development/section_41c_detect_peaks.R
# How often do normal chromatin calls include a lab summit or gene start?
# Unit: one lab position in one public library, on the source genome.
# Inputs: GEO archives GSE60731 and GSE212441, 41a sample labels and
# inventory, 41b reciprocal coordinates.
# Outputs: 41_development/tables/public_calls.rds, public_calls_sources.tsv
# and public_peaks.rds with the original peak coordinates and rank scores.
# Working directory: research/R
# Rscript 41_development/section_41c_detect_peaks.R

suppressPackageStartupMessages(library(dplyr))
source("shared/measurements.R")
source("41_development/peak_calls.R")
geo <- file.path(Sys.getenv("BAP1_WORK", "/data2/codex/work"), "downloads/geo")
tables <- "41_development/tables"
inventory <- read.delim(file.path(tables, "inventory.tsv"))
coordinates <- readRDS(file.path(tables, "mm9_coordinates.rds"))
autosomes <- paste0("chr", 1:19)
data.table::setDTthreads(1L)

# 1. Assign replicates from the GEO title sequence. GSM1486393–95 say DIV3
# in GEO, even though their file names contain 5d. Culture endpoints use
# days 0 and 7. GSE212441 supplies an independent series in mm10.
library_block <- function(mark, first, stages, reps, series = "GSE60731") {
  stage <- rep(stages, each = reps)
  data.frame(name = paste0(mark, "_", stage, "_r", seq_len(reps)),
             accession = paste0("GSM", first + seq_along(stage) - 1L), source = series)
}
libraries <- bind_rows(
  library_block("dhs", 1486381, c("P7","P14","P60","div0","div3","div7","div7bdnf"), 3),
  library_block("dhs", 1486402, c("heart","kidney","liver"), 1),
  library_block("zic", 1486431, c("P7","P60"), 2),
  library_block("ac", 2257519, c("P7","P60"), 2),
  library_block("me3", 6532819, c("div1","div3","div5","div7"), 3, "GSE212441"),
  library_block("me3", 6532843, c("P7","P14","P60"), 3, "GSE212441"),
  library_block("me3", 6532852, "wt", 2, "GSE212441"),
  library_block("me3", 6532854, "kdm6b", 3, "GSE212441"))
titles <- bind_rows(lapply(unique(libraries$source), function(id)
  read.delim(file.path(tables, paste0(id, "_samples.tsv")))[c("sample","title")]))
members <- inventory %>% filter(archive %in% paste0(unique(libraries$source), "_RAW.tar")) %>%
  mutate(accession = sub("_.*", "", member))
libraries <- libraries %>%
  left_join(titles, by = c("accession" = "sample"), relationship = "one-to-one") %>%
  left_join(members, by = "accession", relationship = "one-to-one") %>%
  mutate(build = if_else(source == "GSE60731", "mm9", "mm10"))
if (anyNA(libraries)) {
  print(libraries[!complete.cases(libraries), ])
  stop("Unmatched sample")
}
print(filter(libraries, grepl("^dhs_div3_", name)))

# 2. Read regular compressed BED members without unpacking the whole tar.
# Ranks use all chromosomes including sex chromosomes, with tied ranks averaged.
peak_table <- function(info) {
  cmd <- paste("tar -xOf", shQuote(file.path(geo, info$archive)), shQuote(info$member), "| gzip -dc")
  x <- data.table::fread(cmd = cmd, header = FALSE, sep = "\t", data.table = FALSE)
  stopifnot(ncol(x) %in% c(5L, 9L, 10L), all(x$V3 > x$V2))
  score <- if (ncol(x) == 5L) x$V5 else x$V7
  stopifnot(!anyNA(score))
  p <- data.frame(chrom = x$V1, start = x$V2, end = x$V3,
                  strength = rank(score, ties.method = "average") / nrow(x))
  if (startsWith(info$name, "dhs_")) {
    stopifnot(all(x$V10 >= 0 & x$V10 < p$end - p$start))
    p$summit <- p$start + x$V10
  }
  p
}
anchors <- filter(coordinates, ok401, mm9_chrom %in% autosomes)
mm9 <- transmute(anchors, chrom = mm9_chrom, center = mm9_center)
mm10 <- select(anchors, chrom, center)
first <- peak_table(libraries[1, ])
first_calls <- peak_calls(mm9, first)
print(head(data.frame(mm9, percentile = first_calls$center, near = first_calls$near)))

# 3. Hold the set of lab positions fixed, even for libraries already in mm10.
# A window hit need not cover the central base. Keep both indicators.
all_peaks <- calls <- stats <- list()
for (i in seq_len(nrow(libraries))) {
  info <- libraries[i, ]
  name <- info$name
  p <- if (i == 1) first else peak_table(info)
  sites <- if (info$build == "mm9") mm9 else mm10
  overlap <- if (i == 1) first_calls else peak_calls(sites, p)
  all_peaks[[name]] <- p
  calls[[name]] <- overlap$center
  calls[[paste0(name, "_near")]] <- overlap$near
  stats[[name]] <- data.frame(select(info, name, accession, title, source, member, build),
      n = nrow(p), n_chr = n_distinct(p$chrom), median_width = median(p$end - p$start),
      center_hits = sum(overlap$center > 0), near_hits = sum(overlap$near))
  cat(name, nrow(p), "peaks,", stats[[name]]$center_hits, "center hits\n")
}
public <- bind_cols(anchors, as.data.frame(calls))
stopifnot(!anyDuplicated(names(public)))
saveRDS(public, file.path(tables, "public_calls.rds"))
saveRDS(all_peaks, file.path(tables, "public_peaks.rds"))
data.table::fwrite(bind_rows(stats), file.path(tables, "public_calls_sources.tsv"), sep = "\t")
cat(nrow(public), "positions in", tables, "\n")
