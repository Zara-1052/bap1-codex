# 20_fragments/section_20b_pair_fragments.R
# How many fragments survive when we require agreement between both reads?
# Unit: a fragment from a primary proper pair on mouse chromosomes 1 to 19.
# Inputs: local_bams.tsv from 20a, original alignments and mm10 FASTA index.
# Outputs: tables/bam_counts/*.tsv and complete paired tables in BAP1_PAIR_DIR.
# Working directory: research/R
# Rscript 20_fragments/section_20b_pair_fragments.R

library(data.table)
setDTthreads(2)
source("shared/formats.R")
source("20_fragments/mate_table.R")
work <- Sys.getenv("BAP1_WORK", "/data2/codex/work")
mariner <- file.path(work, "environments/mariner_env")
samtools <- file.path(mariner, "bin/samtools")
mm10 <- fread(file.path(work, "reference_data/mm10.fa.fai"), header = FALSE)
out <- "20_fragments/tables/bam_counts"
pair_dir <- Sys.getenv("BAP1_PAIR_DIR", file.path(Sys.getenv("TMPDIR", tempdir()), "bap1_pairs"))
dir.create(out, recursive = TRUE, showWarnings = FALSE)
dir.create(pair_dir, recursive = TRUE, showWarnings = FALSE)
libraries <- fread("20_fragments/tables/local_bams.tsv")
decoder <- compile_bam_reader(mariner)

# 20b.1  Follow the first P12 library from the BAM header to outer endpoints ----
# The collator groups the primary records. In mate_table.R, pair_mates checks
# names, flags, reciprocal positions and agreement with the reference. Its
# lower mapping quality is the relevant one when both reads must pass.
example_bam <- libraries$bam[1L]
probe <- read_alignments(example_bam, libraries$order[1L], samtools, decoder)
two_pairs <- alignment_block(probe, n_pairs = 2L)$reads
suppressWarnings(close(probe))
print(two_pairs)

# 20b.2  Compare the full template and historical read-1 choices ----
# The old Opus analysis selected read 1 of a proper pair, then also required
# TLEN > 0. A pair with read 1 on the right disappears in that second step.
# Compare both definitions explicitly. Use all pairs for the revised analysis.
count_library <- function(row) {
  cat(format(Sys.time()), "Reading", row$sample, "\n")
  observed <- read_fragment_pairs(row$bam, row$order, samtools, decoder, mm10)
  fragments <- observed$fragments
  counts <- observed$counts
  if (counts["disagree_tlen"] != 0L) stop("Inspect TLEN before read-1 analysis in ", row$sample)
  if (!is.na(row$public_pairs)) {
    stopifnot(counts["all_pairs"] <= row$public_pairs, counts["all_pairs"] >= .4 * row$public_pairs)
  }
  # The read-1 comparator used |TLEN| < 65535 and read-1 MAPQ, whereas
  # the mate-aware count uses the minimum of the two MAPQs.
  read1 <- fragments$span < 65535L
  historical <- read1 & fragments$tlen_pos == 1L
  qc <- cbind(data.table(sample = row$sample, bam = row$bam), as.data.table(as.list(counts)),
              data.table(median_length = median(fragments$span),
                         read1 = sum(read1), read1_q30 = sum(read1 & fragments$q1 >= 30L),
                         historical = sum(historical), historical_q30 = sum(historical & fragments$q1 >= 30L),
                         fraction_kept = sum(historical) / sum(read1)))
  if (startsWith(row$sample, "variant_") || row$assay %in% c("H3K27me3", "Ring1B")) {
    idx <- fread(cmd = paste(shQuote(samtools), "idxstats", shQuote(row$bam)), header = FALSE)
    qc[, records := sum(idx$V3) + sum(idx$V4)]
    qc[, unmapped := sum(idx$V4)]
    if (startsWith(row$sample, "variant_")) stopifnot(qc$records == 2 * counts["all_pairs"])
  }
  if (endsWith(row$sample, "1")) {
    # One proper primary read 1 per template, including sex chromosomes.
    independent <- system2(samtools, c("view", "-c", "-f", "67", "-F", "2316", shQuote(row$bam)), stdout = TRUE)
    stopifnot(as.numeric(independent) == counts["proper"])
    qc[, independent_proper := as.numeric(independent)]
  }
  print(head(fragments, 2))
  print(qc[, .(sample, all_pairs, autosomes, mapq30, historical, fraction_kept)])
  write_fragment_file(fragments, file.path(pair_dir, paste0(row$sample, ".parquet")))
  fwrite(qc, file.path(out, paste0(row$sample, ".tsv")), sep = "\t")
  qc
}

# 20b.3  Keep large, reconstructible paired data separate from the count summaries ----
# To inspect just one preparation set BAP1_BAM_SAMPLES to its name.
focus <- Sys.getenv("BAP1_BAM_SAMPLES")
if (nzchar(focus)) libraries <- libraries[sample %in% strsplit(focus, ",", fixed = TRUE)[[1L]]]
stopifnot(nrow(libraries) > 0L)
bam_counts <- rbindlist(lapply(seq_len(nrow(libraries)), function(i) count_library(libraries[i])), fill = TRUE)
cat("Saved", nrow(bam_counts), "libraries in", out, "\n")
