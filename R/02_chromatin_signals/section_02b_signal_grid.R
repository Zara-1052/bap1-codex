# 02_chromatin_signals/section_02b_signal_grid.R
# Can we recover a mean signal anywhere in the genome from 50 bp runs?
# Unit: a native autosomal BigWig run in one library. Grid bins have width
# 50 bp, with the last bin clipped at the assembly boundary.
# Inputs: individual BigWigs and section 02a's track catalog and hashes.
# Outputs: tables/tracks_qc.tsv, tracks_pilot.tsv, off_grid.tsv, individual_tracks.tsv
# and one HDF5 file per library in the chosen fresh bin directory.
# Working directory: research/R
# Rscript 02_chromatin_signals/section_02b_signal_grid.R

suppressPackageStartupMessages({
  library(rtracklayer)
  library(BSgenome.Mmusculus.UCSC.mm10)
})
source("shared/formats.R")
source("shared/intervals.R")
tables <- "02_chromatin_signals/tables"
bins <- Sys.getenv("BAP1_BINS", "02_chromatin_signals/bins")
dir.create(bins, showWarnings = FALSE, recursive = TRUE)
# By default regenerate every track. A partial run can be continued only
# against the same catalog, source code and saved contents.
continue_grid <- identical(Sys.getenv("BAP1_CONTINUE_GRID"), "yes")
code_hash <- tools::md5sum("02_chromatin_signals/section_02b_signal_grid.R")
workers <- as.integer(Sys.getenv("BAP1_WORKERS", "5"))
tracks <- read.delim(file.path(tables, "chromatin_tracks.tsv"), check.names = FALSE)
hashes <- read.delim(file.path(tables, "track_hashes.tsv"))
stopifnot(identical(hashes$track, tracks$track), all(file.size(tracks$path) == tracks$size))
chromosomes <- paste0("chr", 1:19)
lengths_mm10 <- GenomeInfoDb::seqlengths(Mmusculus)[chromosomes]

# 1. Use all observed runs including zero-valued runs. Reject discontinuities
# rather than filling gaps with zeros. GRanges starts at 1, so subtract one
# from the start alone when moving to [start,end).
signal_grid <- function(bigwig, chrom) {
  n <- unname(lengths_mm10[chrom])
  if (seqlengths(bigwig)[chrom] != n) stop("Assembly mismatch on ", chrom)
  runs <- rtracklayer::import(bigwig, which = GRanges(chrom, IRanges(1L, n)))
  a <- start(runs) - 1L
  b <- end(runs)
  broken <- which(a != c(0L, head(b, -1)) | a %% 50L != 0L | b <= a |
                    !is.finite(runs$score) | runs$score < 0)
  if (length(broken)) {
    print(runs[broken[1]])
    stop("Discontinuous, unaligned or invalid run in ", path(bigwig))
  }
  stopifnot(tail(b, 1) == n)
  bins_per_run <- ceiling(b / 50) - a %/% 50L
  signal <- rep(runs$score, times = bins_per_run)
  stopifnot(length(signal) == ceiling(n / 50))
  list(signal = signal, n_intervals = length(runs))
}

# 2. Locate the six archived off-grid queries per chromosome. The PCG64
# generator supplies only the random integers. Each track sees the same
# windows. The width draw follows all six start draws.
off_grid_windows <- function(chrom) {
  np <- reticulate::import("numpy", convert = FALSE)
  seed <- 4518L + as.integer(sub("chr", "", chrom))
  rng <- np$random$default_rng(seed)
  a <- as.integer(reticulate::py_to_r(rng$integers(3200000L,
                    as.integer(lengths_mm10[chrom] - 100000L), 6L)))
  width <- vapply(seq_along(a), function(i) {
    as.integer(reticulate::py_to_r(rng$integers(501L, 20089L)))
  }, 0L)
  data.frame(chrom, start = a, end = a + width)
}

# Compute an interval mean directly from its touched bins to avoid subtracting
# two nearly equal chromosome totals. Independently ask the BigWig decoder
# for the exact interval mean, with zoom summaries disabled.
inspect_windows <- function(values, windows, bw) {
  windows$integrated <- windows$direct <- NA_real_
  for (i in seq_len(nrow(windows))) {
    a <- windows$start[i]
    b <- windows$end[i]
    j <- (a %/% 50L):(ceiling(b / 50) - 1L)
    bases <- pmin(b, 50 * (j + 1L)) - pmax(a, 50 * j)
    windows$integrated[i] <- sum(bases * values[j + 1L]) / (b - a)
    windows$direct[i] <- reticulate::py_to_r(bw$stats(windows$chrom[i], a, b,
                                                      type = "mean", exact = TRUE))[[1]]
  }
  windows$error <- abs(windows$integrated - windows$direct)
  # Same single-precision envelope as the original off-grid check.
  bad <- which(windows$error > 2e-5 + 5e-6 * abs(windows$direct))
  if (length(bad)) {
    print(windows[bad[1], ])
    stop("Off-grid check failed")
  }
  windows
}

# 3. Follow the first P12 H3K27ac control from runs to two intervals.
example <- signal_grid(BigWigFile(tracks$path[1]), "chr1")
print(example$n_intervals)
print(signal_mean(example$signal, c(3006900, 3006907), c(3007050, 3007218)))

# 4. Repeat library by library. The HDF5 codec stores the original heights
# as float32 without rescaling. Quantiles count bins equally, including the
# last partial bin, matching the original per-chromosome diagnostic.
measure_track <- function(i) {
  file <- tracks$path[i]
  label <- tracks$track[i]
  target <- file.path(bins, paste0(label, ".h5"))
  record <- file.path(bins, paste0(label, ".rds"))
  if (continue_grid && file.exists(target) && file.exists(record)) {
    previous <- readRDS(record)
    if (identical(previous$source, hashes$sha256[i]) &&
        identical(previous$code, code_hash) && identical(previous$check, tools::md5sum(target))) {
      cat(label, "previous output rechecked\n")
      return(previous)
    }
    stop(label, " has changed. Start a fresh bin directory.")
  }
  input <- BigWigFile(file)
  bw <- reticulate::import("pyBigWig", convert = FALSE)$open(file)
  on.exit(bw$close(), add = TRUE)
  # Some headers report more than 2^32 bases. Convert to double in Python
  # before passing the number through R's signed integer interface.
  builtins <- reticulate::import_builtins(convert = FALSE)
  coverage <- reticulate::py_to_r(builtins$float(bw$header()[["nBasesCovered"]]))
  h5 <- reticulate::import("h5py", convert = FALSE)
  store <- h5$File(target, "w")
  on.exit(store$close(), add = TRUE)
  qc <- checks <- list()
  for (chr in chromosomes) {
    block <- signal_grid(input, chr)
    v <- block$signal
    store$create_dataset(chr, data = v, dtype = "f4", chunks = reticulate::tuple(65536L),
                         shuffle = TRUE, compression = "lzf")
    test <- inspect_windows(v, off_grid_windows(chr), bw)
    checks[[chr]] <- data.frame(track = label, test)
    q <- quantile(v, probs = c(.5, .9, .95, .99, .999, 1), type = 7, names = FALSE)
    qc[[chr]] <- data.frame(track = label, chrom = chr, n_intervals = block$n_intervals,
      n_bins = length(v), mean = mean(v), f_zero = mean(v == 0),
      q50 = q[1], q90 = q[2], q95 = q[3], q99 = q[4], q999 = q[5], max = q[6],
      max_error = max(test$error), sha256 = hashes$sha256[i], original_coverage_header = coverage)
  }
  store$flush()
  store$close()
  result <- list(qc = do.call(rbind, qc), windows = do.call(rbind, checks),
                 check = tools::md5sum(target), code = code_hash, source = hashes$sha256[i])
  saveRDS(result, record)
  cat(label, "complete\n")
  result
}

# Pilot and complete panels share the same calculation. The pilot selects
# the first library for each assay and stage in catalog order.
pilot <- tracks$track[!duplicated(tracks[c("mark", "stage")])]
all_tracks <- parallel::mclapply(seq_len(nrow(tracks)), measure_track, mc.cores = workers,
                                mc.preschedule = FALSE)
failed <- which(!vapply(all_tracks, is.list, TRUE))
if (length(failed)) stop(tracks$track[failed[1]], " ", all_tracks[[failed[1]]])
qc <- do.call(rbind, lapply(all_tracks, "[[", "qc"))
off_grid <- do.call(rbind, lapply(all_tracks, "[[", "windows"))
by_track <- dplyr::summarise(dplyr::group_by(qc, track),
    q99 = median(q99), mean = mean(mean), f_zero = mean(f_zero), sha256 = dplyr::first(sha256))
individual <- dplyr::left_join(by_track, tracks, by = "track", relationship = "one-to-one")
data.table::fwrite(qc, file.path(tables, "tracks_qc.tsv"), sep = "\t")
data.table::fwrite(qc[qc$track %in% pilot, ], file.path(tables, "tracks_pilot.tsv"), sep = "\t")
data.table::fwrite(off_grid, file.path(tables, "off_grid.tsv"), sep = "\t")
data.table::fwrite(individual, file.path(tables, "individual_tracks.tsv"), sep = "\t", na = "NA")
cat("Saved", nrow(qc), "chromosome summaries and", nrow(off_grid), "off-grid checks in", tables, "\n")
