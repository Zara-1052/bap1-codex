# 21_variant/section_21b_arms.R
# Can the two sides of an element be compared on exactly the same CpG support?
# Unit: a left or right window at a specified distance from one mm10 center.
# Inputs: 01a–b, lineage and spatial anchors, FASTA, masks and 50 bp track files.
# Outputs: tables/centers.tsv.gz, per-chromosome exclusion and support tables,
# and the full measurement archive in BAP1_ARM_DIR (large, EC2 only).
# Working directory: research/R
# Rscript 21_variant/section_21b_arms.R

library(data.table)
setDTthreads(1L)
source("shared/formats.R")
source("shared/intervals.R")
source("21_variant/arm_measurements.R")
source("20_fragments/site_inputs.R")
work <- Sys.getenv("BAP1_WORK", "/data2/codex/work")
bins <- Sys.getenv("BAP1_BINS","02_chromatin_signals/bins")
repos <- Sys.getenv("BAP1_REPOS","/data2/codex/repos")
out <- "21_variant/tables"
qc <- file.path(out,"arms")
arm_dir <- Sys.getenv("BAP1_ARM_DIR", file.path(Sys.getenv("TMPDIR", tempdir()), "bap1_arms"))
dir.create(qc, recursive = TRUE, showWarnings = FALSE)
dir.create(arm_dir, recursive = TRUE, showWarnings = FALSE)
fasta <- file.path(work,"reference_data/mm10.fa")
mm10 <- fread(paste0(fasta,".fai"), header = FALSE)
tracks <- fread("../manifests/chromatin_tracks.tsv")[role == "primary"]
pools <- readRDS("01_measurements/tables/library_qc.rds")
chromosomes <- paste0("chr", 1:19)
focus <- Sys.getenv("BAP1_ARM_CHROM")
if (nzchar(focus)) chromosomes <- strsplit(focus, ",", fixed = TRUE)[[1L]]

# 21b.1  Give every center a stable identifier before assigning distances ----
# Lineage sites come from the normal atlas. ATAC and H2AK119ub are alternative
# references selected in the Bap1 cohort. Repeated positions in different
# references remain independent requests, even if their measurements agree.
lineage <- as.data.table(anchor_table("lineage",
                                      c("chrom","center","primary","ref_type")))
lineage[, index := .I - 1L]
centers <- lineage[primary == TRUE, .(chrom, center, reference = "lineage", index, group = as.character(ref_type))]
for (mark in c("atac","ub")) {
  peaks <- as.data.table(anchor_table(mark,
                                      c("chrom","center","clean","clean_2k","direction")))
  peaks[, index := .I - 1L]
  centers <- rbind(centers, peaks[clean & clean_2k, .(chrom, center, reference = mark,
                                                      index, group = as.character(direction))])
}
centers[, c("id","center","chrom") := list(.I - 1L, as.integer(center), as.character(chrom))]
stopifnot(!anyDuplicated(centers, by = c("chrom","center","reference")))
print(centers[, .N, by = reference])
fwrite(centers, file.path(out,"centers.tsv.gz"), sep = "\t", na = "NA")
blacklist_files <- file.path(repos,"mariner_hi-c",
                             c("tads/cre_artifact_blacklist.bed","abc/reference/mm10_merged_blacklist.bed"))
blacklist <- rbindlist(lapply(blacklist_files, fread, header = FALSE, select = 1:3,
                               col.names = c("chrom","start","end")))

# 21b.2  Compare interval means against direct single-window measurements ----
# The original NumPy generator selects the probe index. Coordinates, weights,
# common-site assignment and the independent mean are calculated below in R.
check_signal <- function(x, windows, scores, probes) {
  errors <- vapply(probes, function(i) {
    a <- windows$start[i]
    b <- windows$end[i]
    bins <- (a %/% 50L):((b - 1L) %/% 50L)
    overlap <- pmin((bins + 1L) * 50L, b) - pmax(bins * 50L, a)
    stopifnot(sum(overlap) == b - a)
    direct <- sum(overlap * x[bins + 1L]) / (b - a)
    abs(scores[i] - direct)
  }, numeric(1))
  if (any(errors > 1e-5 + abs(scores[probes]) * 1e-5)) stop("Partial-bin integral failed")
  errors
}

# 21b.3  Work one chromosome at a time ----
# A site contributes only when both sides have at least three common CpGs
# and neither contains an N. Keep excluded measurements to inspect the loss.
measure_arms <- function(chr) {
  cat(format(Sys.time()), chr, "assigning windows\n")
  size <- mm10[V1 == chr, V2]
  request <- make_arms(centers[chrom == chr], size, blacklist[chrom == chr])
  windows <- request$arms
  fwrite(request$excluded, file.path(qc,paste0(chr,"_excluded.tsv.gz")), sep = "\t")
  if (chr == chromosomes[1]) {
    inspect <- windows$id[1]
    print(windows[id == inspect])
  }
  cpg <- readRDS(file.path("01_measurements/sites",paste0(chr,".rds")))
  dna <- arm_cpg(windows, cpg, pools$sample_id)
  region <- GenomicRanges::GRanges(chr, IRanges::IRanges(1L, size))
  sequence <- Rsamtools::scanFa(fasta, param = region)[[1L]]
  bases <- sequence_composition(sequence, windows$start, windows$end)
  rows <- cbind(windows, dna[, .(nref,ncg)], bases, dna[, !c("nref","ncg")])
  chromosome_number <- as.integer(sub("chr","",chr))
  np <- reticulate::import("numpy", convert = FALSE)
  random <- np$random$default_rng(62117L + chromosome_number)
  probes <- rows[, .(i = .I[as.integer(reticulate::py_to_r(random$choice(as.integer(.N)))) + 1L]),
                 by = .(band, reference, side)]
  for (i in probes$i) {
    idx <- which(cpg$common & cpg$pos >= rows$start[i] & cpg$pos < rows$end[i])
    stopifnot(length(idx) == rows$ncg[i])
    if (length(idx)) {
      means <- apply(cpg$milli[idx,,,drop=FALSE], c(2L,3L), mean) / 10
      for (mark in c("mc","hmc")) {
        observed <- as.numeric(rows[i, paste0(pools$sample_id,"_",mark), with = FALSE])
        stopifnot(max(abs(observed - means[,mark])) <= 1e-5)
      }
    }
  }
  fwrite(probes, file.path(qc,paste0(chr,"_cpg_checks.tsv")), sep = "\t")
  rm(cpg, sequence, dna)
  gc(verbose = FALSE)

  # Integrate relative signal by bases, including partial terminal bins.
  # This is distinct from the equal weight given to individual CpGs above.
  signal_checks <- list()
  index_by_band <- split(seq_len(nrow(windows)), windows$band)
  rng <- np$random$default_rng(3913L + chromosome_number)
  for (track in tracks$track) {
    signal <- read_h5(file.path(bins,paste0(track,".h5")), chr)
    y <- single_precision(signal_mean(signal, windows$start, windows$end))
    stopifnot(all(is.finite(y)), min(y) > -1e-5)
    chosen <- vapply(index_by_band, function(index) {
      index[as.integer(reticulate::py_to_r(rng$choice(as.integer(length(index))))) + 1L]
    }, integer(1))
    errors <- check_signal(signal, windows, y, chosen)
    signal_checks[[track]] <- data.table(track = track, band = windows$band[chosen], row = chosen,
                                         error = errors)
    set(rows, j = track, value = y)
  }
  fwrite(rbindlist(signal_checks), file.path(qc,paste0(chr,"_signal_checks.tsv.gz")), sep = "\t")
  left <- rows[side == "L", .(chrom, id, reference, band, ncg, ns, width = end - start)]
  right <- rows[side == "R", .(chrom, id, reference, band, ncg, ns, width = end - start)]
  stopifnot(identical(left$id,right$id), identical(left$band,right$band),
            all(left$width == right$width), !anyDuplicated(left, by = c("id","band")))
  support <- left[, .(id, chrom, reference, band, calls = pmin(ncg, right$ncg),
                      masked_bases = ns + right$ns > 0)]
  support[, eligible := calls >= 3 & !masked_bases]
  support[, eligible5 := calls >= 5 & !masked_bases]
  fwrite(support, file.path(qc,paste0(chr,"_support.tsv.gz")), sep = "\t")
  float_columns <- c(as.vector(outer(pools$sample_id,c("mc","hmc"),paste,sep="_")),tracks$track)
  write_arm_file(rows, file.path(arm_dir,paste0(chr,".parquet")), float_columns)
  cat(chr, nrow(rows), "arms and", sum(support$eligible), "eligible pairs\n")
}
for (chr in chromosomes) {
  measure_arms(chr)
  gc(verbose = FALSE)
}

# Keep chromosome-level exclusions separate from summary denominators.
if (!nzchar(focus)) {
  all_pairs <- rbindlist(lapply(file.path(qc, paste0(chromosomes,"_support.tsv.gz")), fread))
  support <- all_pairs[, .(n = .N, chromosomes = uniqueN(chrom), median = as.numeric(median(calls)),
                           eligible = sum(eligible), eligible5 = sum(eligible5)), by = .(reference, band)]
  support <- merge(support, distance_bands, by = "band")
  print(support)
  fwrite(support, file.path(out,"support.tsv"), sep = "\t")
}
cat("Saved support and single-window checks in", qc, "\n")
