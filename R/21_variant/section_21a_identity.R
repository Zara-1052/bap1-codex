# 21_variant/section_21a_identity.R
# Which numbered H2A.Z-family tracks belong to each alignment and sequencing run?
# Unit: a 1 kb autosomal bin, compared across 34 adult preparations.
# Inputs: 20a BAM inventory, indexed lab alignments, mm10 50 bp signals and track key.
# Outputs: tables/bam_matches.tsv, splits.tsv, historical/splits.tsv, reassigned_tracks.tsv.
# Working directory: research/R
# Rscript 21_variant/section_21a_identity.R

library(data.table)
setDTthreads(1L)
source("shared/formats.R")
work <- Sys.getenv("BAP1_WORK", "/data2/codex/work")
signals <- Sys.getenv("BAP1_BINS","02_chromatin_signals/bins")
out <- "21_variant/tables"
history <- file.path(out,"historical")
dir.create(history, recursive = TRUE, showWarnings = FALSE)
mm10 <- fread(file.path(work,"reference_data/mm10.fa.fai"), header = FALSE)
bams <- fread("20_fragments/tables/local_bams.tsv")[startsWith(sample, "variant_")]
tracks <- fread("../manifests/chromatin_tracks.tsv")[role == "primary"]
chromosomes <- c("chr19","chr10")

# 21a.1  Count the left central base from read 1 of a proper pair ----
# Unlike the two-mate route in 20b, this identity check uses the aligner's
# absolute TLEN and omits zero-length templates. Read 1 may be on either side.
# Rsamtools returns 1-based positions. Subtract one for the 0-based bin key.
bin_midpoints <- function(path, chrom, size) {
  region <- GenomicRanges::GRanges(chrom, IRanges::IRanges(1, size))
  fields <- c("flag","pos","mpos","isize")
  x <- Rsamtools::scanBam(path, param = Rsamtools::ScanBamParam(which = region, what = fields))[[1L]]
  keep <- bitwAnd(x$flag, 64L) != 0L & bitwAnd(x$flag, 2L) != 0L &
          bitwAnd(x$flag, 2304L) == 0L & x$isize != 0L
  if (anyNA(keep)) stop("Missing BAM fields in ", path)
  midpoint <- pmin(x$pos[keep], x$mpos[keep]) - 1L + (abs(x$isize[keep]) - 1L) %/% 2L
  stopifnot(length(midpoint) > 50000L, all(midpoint >= 0L & midpoint < size))
  # Ignore the final partial bin in both assays.
  tabulate(1L + midpoint %/% 1000L, nbins = size %/% 1000L)
}

bin_signal <- function(track, chrom, size) {
  x <- read_h5(file.path(signals, paste0(track, ".h5")), chrom)
  n <- size %/% 1000L
  stopifnot(length(x) >= 20L * n, all(x >= 0))
  colMeans(matrix(x[seq_len(20L * n)], nrow = 20L))
}

# 21a.2  Rank all 34 candidate tracks, including other antibodies ----
# Depth normalization and log1p limit the influence of highly covered bins.
# Rank 1 means no alternative has a larger Pearson correlation.
normalize <- function(x) log1p(sweep(x, 2, colMeans(x), "/"))
matches <- list()
for (chr in chromosomes) {
  size <- mm10[V1 == chr, V2]
  cat(chr, size %/% 1000L, "complete 1 kb bins\n")
  x <- vapply(bams$bam, bin_midpoints, integer(size %/% 1000L), chrom = chr, size = size)
  y <- vapply(bams$track, bin_signal, numeric(size %/% 1000L), chrom = chr, size = size)
  rho <- cor(normalize(x), normalize(y))
  matches[[chr]] <- rbindlist(lapply(seq_len(nrow(bams)), function(i) {
    data.table(chrom = chr, bam = bams$sample[i], track = bams$track, nominal = bams$track[i],
               observed_pairs = sum(x[,i]), cor = rho[i,], rank = rank(-rho[i,], ties.method = "min"))
  }))
}
mapping <- rbindlist(matches)
best <- mapping[rank == 1L]
print(best[, .(matched = sum(track == nominal), n = .N, lowest = min(cor)), by = chrom])
if (nrow(best) != 2L * nrow(bams) || any(best$nominal != best$track)) {
  print(best[nominal != track])
  stop("Resolve BAM identities before using the run-based split")
}
fwrite(mapping, file.path(out,"bam_matches.tsv"), sep = "\t")

# 21a.3  Separate sequencing runs before checking reproducibility ----
# H2A.Zac control and mutant replicate numbers do not have the same run
# order. Preserve the obsolete number split alongside the run-based one.
rep_A <- list(atac = 1:3, ac = 1:3, ub = c(1L,3L,4L), me3 = 1:2,
              k36me2 = 1:2, k36me3 = 1:3, ring = 1L, z = 1:3, zac = 1:3, zub = 1:3)
split_by_number <- tracks[stage == "adult" & mark %in% names(rep_A), .(track, mark, condition, replicate)]
split_by_number[, split := ifelse(replicate %in% rep_A[[mark[1L]]], "A", "B"), by = mark]
run_info <- bams[, .(track, flowcell_lane, run = as.integer(sub("^[^:]+:([0-9]+):.*$", "\\1", flowcell_lane)))]
split_by_run <- copy(split_by_number)
stopifnot(setequal(split_by_run[mark %in% c("z","zac","zub"),track],run_info$track))
split_by_run[run_info, on = "track", split := ifelse(i.run %in% c(190,239,354), "A","B")]
changed <- merge(split_by_run, split_by_number[, .(track, old = split)], by = "track")[old != split]
print(merge(changed, run_info, by = "track"))
balance <- split_by_run[, .(ctrl = sum(condition == "ctrl"), mut = sum(condition == "mut")), by = .(mark, split)]
stopifnot(all(balance$ctrl == balance$mut & balance$ctrl > 0))
fwrite(split_by_run, file.path(out,"splits.tsv"), sep = "\t")
fwrite(split_by_number, file.path(history,"splits.tsv"), sep = "\t")
fwrite(merge(changed, run_info, by = "track"), file.path(out,"reassigned_tracks.tsv"), sep = "\t")
cat(nrow(changed), "reassignments. Saved matches, splits and changes under", out, "\n")
